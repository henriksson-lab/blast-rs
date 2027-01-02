//! Whole searches in the less common modes: sources with masks, ranges or offsets, long
//! queries, custom matrices, filters after the traceback.
mod common;
use blast_rs::algo::blast::core::{blast_def::*, blast_options::*, blast_program::*};
use common::{Rng, search::*};

type Tune = fn(&mut Opts);

/// `len`: letters per query; the database has relatives of parts of them.
fn data(seed: u64, count: usize, len: usize, coding: bool) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut g = Rng(seed);
    let q: Vec<Vec<u8>> = (0..count).map(|_| random(&mut g, len, coding)).collect();
    let mut db = vec![];
    for b in &q {
        for k in 0..12 {
            let n = b.len().min(if coding { 300 } else { 900 });
            let at = g.below((b.len() - n) as u64 + 1) as usize;
            let r = k as f64 / 12.;
            let mut s = random(&mut g, 35, coding);
            s.extend(mutate(&mut g, &b[at..at + n], if coding { 0.7 } else { 0.2 } * r, 0.03 * r, coding));
            s.extend(random(&mut g, 40, coding));
            if k % 3 == 1 { s.extend(mutate(&mut g, &b[at..at + n / 2], 0.1, 0.01, coding)) }
            if k % 4 == 2 && !coding { s = s.iter().rev().map(|&c| if c < 4 { 3 - c } else { c }).collect() }
            db.push(s)
        }
    }
    for _ in 0..12 { let n = g.range(60, 900) as usize; db.push(random(&mut g, n, coding)) }
    (q, db)
}
fn check(name: &str, spec: &Spec, least: usize) {
    let o = compare(name, spec);
    let hits = o.matches("  hsp ").count();
    println!("  {name}: {hits} alignments, {} with gaps", o.lines().filter(|l| l.starts_with("  hsp") && l.contains(" 0x")).count());
    if std::env::var_os("SHOW").is_some() { println!("{o}") }
    assert!(hits >= least, "{name}: too few alignments\n{}", &o[..o.len().min(6000)]);
}
fn run(program: EBlastProgramType, count: usize, len: usize, source: Source, cases: &[(&str, &'static str, Tune)]) {
    for (i, &(name, filter, tune)) in cases.iter().enumerate() {
        let coding = program & 3 != 0;
        let (mut q, mut db) = data(1000 + program as u64 * 7 + i as u64, count, len, coding);
        let mut g = Rng(3);
        if coding && program & 1 == 0 { q = q.iter().map(|s| to_dna(&mut g, s)).collect() }
        if coding && program & 2 == 0 { db = db.iter().map(|s| to_dna(&mut g, s)).collect() }
        let mut s = Spec::new(program, q, db, filter, tune);
        s.source = source;
        check(&format!("{name} {source:?} {len}"), &s, if name.contains("level") { 1 } else { 5 });
    }
}

#[test]
fn one_hit() {
    run(eBlastTypeBlastp, 2, 250, Source::Plain, &[
        ("one hit", "F", |x| unsafe { (*x.word).window_size = 0 }),
        ("one hit, composition", "F", |x| unsafe { (*x.word).window_size = 0; x.composition(2); }),
    ]);
}
#[test]
fn scanners() {
    // Table width and step follow from the word size and the number of query words.
    run(eBlastTypeBlastn, 1, 110, Source::Plain, &[("words of 7", "F", |x| { x.blastn().lookup(false, 0., 7); })]);
    run(eBlastTypeBlastn, 1, 500, Source::Plain, &[("words of 9", "F", |x| { x.blastn().lookup(false, 0., 9); }), ("words of 8", "F", |x| { x.blastn().lookup(false, 0., 8); })]);
    run(eBlastTypeBlastn, 1, 14000, Source::Plain, &[("words of 9", "F", |x| { x.blastn().lookup(false, 0., 9); })]);
    run(eBlastTypeBlastn, 1, 28000, Source::Plain, &[("words of 9", "F", |x| { x.blastn().lookup(false, 0., 9); })]);
    run(eBlastTypeBlastn, 1, 6000, Source::Plain, &[("words of 10", "F", |x| { x.blastn().lookup(false, 0., 10); }), ("words of 11", "F", |x| { x.blastn(); }), ("words of 12", "F", |x| { x.blastn().lookup(false, 0., 12); })]);
    run(eBlastTypeBlastn, 1, 15000, Source::Plain, &[("words of 12", "F", |x| { x.blastn().lookup(false, 0., 12); }), ("words of 10", "F", |x| { x.blastn().lookup(false, 0., 10); })]);
    run(eBlastTypeBlastn, 1, 24000, Source::Plain, &[("words of 6", "F", |x| { x.blastn().lookup(false, 0., 6); }), ("words of 7", "F", |x| { x.blastn().lookup(false, 0., 7); }), ("words of 8", "F", |x| { x.blastn().lookup(false, 0., 8); })]);
}
#[test]
fn long_masked_query() {
    // Few words at positions beyond 32767: the table with 32-bit positions.
    let tunes: [(&str, Tune); 5] = [("words of 11", |x| { x.blastn(); }), ("words of 12", |x| { x.blastn().lookup(false, 0., 12); }), ("words of 8", |x| { x.blastn().lookup(false, 0., 8); }), ("words of 9", |x| { x.blastn().lookup(false, 0., 9); }), ("words of 7", |x| { x.blastn().lookup(false, 0., 7); })];
    for (i, (name, tune)) in tunes.into_iter().enumerate() {
        let (mut q, db) = data(2000 + i as u64, 1, 2000, false);
        let mut long: Vec<u8> = q[0][..1000].to_vec();
        long.extend([0; 40000]);
        long.extend(&q[0][1000..]);
        q[0] = long;
        let mut s = Spec::new(eBlastTypeBlastn, q, db, "D", tune);
        check(name, &s, 5);
        s.filter = "F";
        s.lower = Some((1000, 40999));
        check(&format!("{name}, masked"), &s, 5);
        s.filter = "m";                                  // masked for the lookup table only
        check(&format!("{name}, soft masked"), &s, 5);
    }
}
#[test]
fn masked_subjects() {
    for kind in [eSoftSubjMasking, eHardSubjMasking] {
        run(eBlastTypeBlastn, 1, 700, Source::Masked(kind), &[
            ("blastn", "F", |x| { x.blastn(); }), ("words of 7", "F", |x| { x.blastn().lookup(false, 0., 7); }), ("words of 6", "F", |x| { x.blastn().lookup(false, 0., 6); }),
            ("megablast", "F", |x| { x.megablast(); }), ("discontiguous", "F", |x| { x.discontiguous(11, 18, 0); }),
        ]);
        run(eBlastTypeBlastn, 1, 24000, Source::Masked(kind), &[("words of 8", "F", |x| { x.blastn().lookup(false, 0., 8); }), ("blastn", "F", |x| { x.blastn(); })]);
        run(eBlastTypeBlastp, 2, 250, Source::Masked(kind), &[("blastp", "F", |_| {}), ("one hit", "F", |x| unsafe { (*x.word).window_size = 0 })]);
        run(eBlastTypeTblastn, 1, 250, Source::Masked(kind), &[("tblastn", "F", |_| {})]);
    }
}
#[test]
fn partial_subjects() {
    run(eBlastTypeBlastn, 1, 700, Source::Partial, &[("blastn", "F", |x| { x.blastn(); }), ("megablast", "F", |x| { x.megablast(); })]);
    run(eBlastTypeTblastn, 1, 250, Source::Partial, &[("tblastn", "F", |_| {})]);
}
#[test]
fn sra_offsets() {
    for n in [1, 3] {
        run(eBlastTypeBlastn, 1, 700, Source::Sra(n), &[("blastn", "F", |x| { x.blastn(); }), ("ungapped", "F", |x| { x.blastn().ungapped(); })]);
        run(eBlastTypeTblastn, 1, 250, Source::Sra(n), &[("tblastn", "F", |_| {}), ("ungapped", "F", |x| { x.composition(0).ungapped(); })]);
    }
}
#[test]
fn subjects_not_a_database() {
    run(eBlastTypeBlastp, 2, 250, Source::Subjects, &[("blastp", "F", |_| {}), ("composition", "F", |x| { x.composition(2); })]);
    run(eBlastTypeBlastn, 1, 700, Source::Subjects, &[("blastn", "F", |x| { x.blastn(); })]);
    run(eBlastTypeTblastn, 1, 250, Source::Subjects, &[("tblastn", "F", |_| {})]);
}
#[test]
fn custom_nucleotide_matrix() {
    run(eBlastTypeBlastn, 1, 700, Source::Plain, &[
        ("matrix only", "F", |x| { rm(x); }),
        ("complexity adjusted", "F", |x| unsafe { rm(x); (*x.score).complexity_adjusted_scoring = 1 }),
        ("mask level 80", "F", |x| unsafe { rm(x); (*x.hit).mask_level = 80 }),
        ("mask level 20, adjusted", "F", |x| unsafe { rm(x); (*x.hit).mask_level = 20; (*x.score).complexity_adjusted_scoring = 1 }),
    ]);
}
fn rm(x: &mut Opts) { unsafe {
    x.blastn().lookup(false, 0., 11).scores(false, 0, 0, None, 30, 6).hits(10., 500, 0, 0);
    (*x.score).matrix = Some(c"nt.matrix".into());
    (*x.score).reward = 0; (*x.score).penalty = 0;
    (*x.hit).cutoff_score = 180;
} }
#[test]
fn smith_waterman_nucleotide() {
    run(eBlastTypeBlastn, 1, 400, Source::Plain, &[("Smith-Waterman", "F", |x| unsafe { x.blastn(); (*x.ext).e_prelim_gap_ext = eSmithWatermanScoreOnly; (*x.ext).e_tback_ext = eSmithWatermanTbckFull })]);
}
#[test]
fn chaining() {
    run(eBlastTypeBlastp, 2, 400, Source::Plain, &[("restricted, all", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM62"), 11, 1).hits(1e-6, 5000, 0, 0); }), ("chaining", "F", |x| unsafe { (*x.ext).chaining = 1 }), ("restricted", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM62"), 11, 1).hits(1e-12, 5000, 0, 0); })]);
}
#[test]
fn filters_after_traceback() {
    for p in [eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypeBlastn] {
        let (l, n) = if p == eBlastTypeBlastn { (700, 2) } else { (240, 2) };
        let mut cases: Vec<(&str, &'static str, Tune)> = vec![("best hit", "F", |x| { base(x).best_hit(0.1, 0.1); }), ("best hit, wide", "F", |x| { base(x).best_hit(0.25, 0.05); })];
        cases.extend([("culling", "F", (|x| { base(x).culling(1); }) as Tune), ("culling 2 after", "F", |x| unsafe { base(x).culling(2); (&mut *x.hit).hsp_filt_opt.as_mut().unwrap().culling_stage = eTracebackSearch }), ("best hit after", "F", |x| unsafe { base(x).best_hit(0.1, 0.1); (&mut *x.hit).hsp_filt_opt.as_mut().unwrap().best_hit_stage = eTracebackSearch })]);
        for (i, &(name, filter, tune)) in cases.iter().enumerate() {
            let (mut q, db) = data(3000 + 10 * p as u64 + i as u64, n, l, p & 3 != 0);
            if p == eBlastTypeBlastx { let mut g = Rng(1); q = q.iter().map(|s| to_dna(&mut g, s)).collect() }
            check(&format!("{name}, program {p}"), &Spec::new(p, q, db, filter, tune), 1);
        }
    }
}
fn base(x: &mut Opts) -> &mut Opts { if x.program == eBlastTypeBlastn { x.blastn() } else { x } }
#[test]
fn long_protein_query() {
    run(eBlastTypeBlastp, 1, 66000, Source::Plain, &[("thick backbone", "F", |_| {}), ("one hit", "F", |x| unsafe { (*x.word).window_size = 0 }), ("words of 6", "F", |x| { x.lookup(false, 21., 6); })]);
}
#[test]
fn split_subjects() {
    // Subjects longer than the pieces the engine cuts them into (5 million bases).
    let (q, mut db) = data(4000, 1, 900, false);
    let mut g = Rng(8);
    let mut long = random(&mut g, 5_100_000, false);
    for at in [4_999_500, 4_990_000, 100, 5_050_000] { long.splice(at..at + 900, mutate(&mut g, &q[0], 0.03, 0.002, false)); }
    db.truncate(4);
    db.push(long);
    check("megablast", &Spec::new(eBlastTypeBlastn, q.clone(), db.clone(), "F", |x| { x.megablast(); }), 5);
    check("blastn", &Spec::new(eBlastTypeBlastn, q, db, "F", |x| { x.blastn(); }), 5);
}
#[test]
fn separate_steps() {
    for (p, tune) in [(eBlastTypeBlastp, (|_| {}) as Tune), (eBlastTypeBlastp, |x| { x.composition(2); }), (eBlastTypeBlastn, |x| { x.megablast(); }), (eBlastTypeRpsBlast, |_| {})] {
        let (mut q, db) = data(5000 + p as u64, 2, if p == eBlastTypeBlastn { 800 } else { 250 }, p != eBlastTypeBlastn);
        if p == eBlastTypeRpsBlast { for s in &mut q { let mut g = Rng(4); s.extend(mutate(&mut g, &db[25], 0.3, 0.01, true)) } }
        let mut s = Spec::new(p, q, db, "F", tune);
        s.steps = Steps::Two;
        check(&format!("program {p}"), &s, 3);
    }
}
#[test]
fn index_search() {
    let (q, db) = data(6000, 2, 900, false);
    for (name, tune) in [("megablast", (|x| { x.megablast(); }) as Tune), ("blastn", |x| { x.megablast().extend(0, 30., 100.).scores(false, -3, 2, None, 5, 2); })] {
        let mut s = Spec::new(eBlastTypeBlastn, q.clone(), db.clone(), "F", tune);
        s.steps = Steps::Index;
        check(name, &s, 5);
    }
    let mut g = Rng(2);
    let db: Vec<Vec<u8>> = (0..24).map(|_| random(&mut g, 1500, false)).collect();
    let reads: Vec<Vec<u8>> = (0..40).map(|i| { let d = &db[i % 24]; let at = g.below(d.len() as u64 - 120) as usize; let mut r = d[at..at + 110].to_vec(); if i % 3 > 0 { r[4] ^= 1; r[104] ^= 2 } r }).collect();
    // One alignment for each read: the finder leaves out the overhangs that joining two reads in C.
    let mut s = Spec::new(eBlastTypeMapping, reads, db, "m F", |x| { x.magicblast(); });
    s.steps = Steps::Index;
    check("reads", &s, 20);
}
#[test]
fn rps_one_hit() {
    let mut g = Rng(17);
    let db: Vec<Vec<u8>> = (0..12).map(|_| random(&mut g, 150, true)).collect();
    let mut q = random(&mut g, 60, true);
    for (k, d) in db[..4].iter().enumerate() { q.extend(mutate(&mut g, d, 0.15 * k as f64, 0.01, true)) }
    check("rps, one hit", &Spec::new(eBlastTypeRpsBlast, vec![q], db, "F", |x| unsafe { (*x.word).window_size = 0 }), 3);
}
#[test]
fn deep_culling() {
    // Hundreds of alignments over the same region, so that nodes of the interval tree split and are pruned.
    let mut g = Rng(18);
    let q = random(&mut g, 600, true);
    let db: Vec<Vec<u8>> = (0..400).map(|k| { let n = if k % 3 == 0 { 599 } else { g.range(60, 500) as usize }; let at = g.below(600 - n as u64) as usize; let r = 0.1 + 0.6 * (k % 40) as f64 / 40.; mutate(&mut g, &q[at..at + n], r, 0.005, true) }).collect();
    check("culling 5", &Spec::new(eBlastTypeBlastp, vec![q.clone()], db.clone(), "F", |x| { x.culling(5); }), 5);
    check("culling 25", &Spec::new(eBlastTypeBlastp, vec![q.clone()], db.clone(), "F", |x| { x.culling(25); }), 25);
    check("culling 40 after", &Spec::new(eBlastTypeBlastp, vec![q], db, "F", |x| unsafe { x.culling(40); (&mut *x.hit).hsp_filt_opt.as_mut().unwrap().culling_stage = eTracebackSearch }), 40);
}
