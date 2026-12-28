//! Whole searches with the other programs: patterns, profiles, RPS databases, read mapping.
mod common;
use blast_rs::algo::blast::core::{blast_options::*, blast_program::*};
use common::{Rng, profiles::From, search::*};

type Tune = fn(&mut Opts);

fn check(name: &str, spec: &Spec, least: usize) {
    let o = compare(name, spec);
    let hits = o.matches("  hsp ").count();
    println!("  {name}: {hits} alignments, {} with gaps", o.lines().filter(|l| l.starts_with("  hsp") && l.contains(" 0x")).count());
    if std::env::var_os("SHOW").is_some() { println!("{o}") }
    assert!(hits >= least, "{name}: too few alignments\n{}", &o[..o.len().min(6000)]);
}
fn relatives(g: &mut Rng, base: &[Vec<u8>], protein: bool, keep: &[u8]) -> Vec<Vec<u8>> {
    let mut db = vec![];
    for b in base {
        for k in 0..12 {
            let mut s = random(g, 30, protein);
            let r = k as f64 / 12. * if protein { 0.7 } else { 0.2 };
            let half = b.len() / 2;
            s.extend(mutate(g, &b[..half], r, 0.02, protein));
            s.extend(keep);
            s.extend(mutate(g, &b[half + keep.len()..], r, 0.02, protein));
            s.extend(random(g, 25, protein));
            db.push(s)
        }
    }
    for _ in 0..25 { let n = g.range(60, 700) as usize; db.push(random(g, n, protein)) }
    db
}
/// Queries with `keep` in the middle, and a database where relatives have it too.
fn family(seed: u64, count: usize, len: usize, protein: bool, keep: &[u8]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut g = Rng(seed);
    let base: Vec<Vec<u8>> = (0..count).map(|_| { let mut s = random(&mut g, len, protein); let at = len / 2; s[at..at + keep.len()].copy_from_slice(keep); s }).collect();
    let db = relatives(&mut g, &base, protein, keep);
    (base, db)
}

#[test]
fn phi_blastp() {
    let keep = "GACWHKLYTDRC";
    let cases: &[(&str, Tune)] = &[
        ("short pattern", |x| { x.pattern(c"G-A-C-[WF]-H"); }),
        ("with gaps", |x| { x.pattern(c"G-x(2)-W-x(1,3)-L"); }),
        ("excluded letters", |x| { x.pattern(c"C-{P}-[HKR]-x-[LIVM]-[FYW]"); }),
        ("long", |x| { x.pattern(c"G-A-C-W-H-[KR]-L-Y-[ST]-D-R-C"); }),
        ("very long", |x| { x.pattern(c"G-A-C-W-x(5)-D-x(2)-x(18)-x(6)"); }),
        ("very long, varying", |x| { x.pattern(c"G-A-x(1,4)-H-x(3,5)-D-x(10,14)-x(20)"); }),
        ("BLOSUM80", |x| { x.pattern(c"G-A-C-[WF]-H").scores(false, 0, 0, Some(c"BLOSUM80"), 10, 1); }),
        ("PAM70", |x| { x.pattern(c"G-A-C-[WF]-H").scores(false, 0, 0, Some(c"PAM70"), 10, 1); }),
    ];
    for (i, &(name, tune)) in cases.iter().enumerate() {
        let (q, db) = family(500 + i as u64, 1, 260, true, &encode(keep, true));
        check(name, &Spec::new(eBlastTypePhiBlastp, q, db, "F", tune), 5);
    }
}
fn profiles(program: EBlastProgramType, cases: &[(&str, From, Tune)]) {
    for (i, &(name, from, tune)) in cases.iter().enumerate() {
        let (q, mut db) = family(700 + i as u64, 1, 210, true, &[]);
        if program & 2 == 0 { let mut g = Rng(9); db = db.iter().map(|s| to_dna(&mut g, s)).collect() }
        let mut s = Spec::new(program, q, db, "F", tune);
        s.from = from;
        check(name, &s, 5);
    }
}
#[test]
fn psiblast() {
    profiles(eBlastTypePsiBlast, &[                 // ungapped: the C core aborts (s_GetCutoffEvalue)
        ("from an alignment", From::Msa, |_| {}),
        ("domain alignment", From::Cdd, |_| {}),
        ("frequency ratios", From::Ratios, |_| {}),
        ("pseudocount", From::Msa, |x| unsafe { (*x.psi).pseudo_count = 10 }),
        ("NSG", From::Msa, |x| unsafe { (*x.psi).nsg_compatibility_mode = 1 }),
        ("unaligned ignored", From::Msa, |x| unsafe { (*x.psi).ignore_unaligned_positions = 1 }),
        ("BLOSUM45", From::Msa, |x| { x.scores(false, 0, 0, Some(c"BLOSUM45"), 14, 2); }),
        ("PAM30", From::Msa, |x| { x.scores(false, 0, 0, Some(c"PAM30"), 9, 1); }),
        ("one hit", From::Msa, |x| { x.word(0, 7.); }),
        ("words of 2", From::Msa, |x| { x.lookup(false, 0., 2); }),
        ("composition 1", From::Msa, |x| { x.composition(1); }),
        ("Smith-Waterman", From::Msa, |x| unsafe { (*x.ext).e_tback_ext = eSmithWatermanTbck; x.composition(1); }),
        ("Smith-Waterman everywhere", From::Msa, |x| unsafe { (*x.ext).e_prelim_gap_ext = eSmithWatermanScoreOnly; (*x.ext).e_tback_ext = eSmithWatermanTbckFull }),
    ]);
}
#[test]
fn psitblastn() {
    profiles(eBlastTypePsiTblastn, &[
        ("plain", From::Msa, |_| {}),
        // Composition with a profile against translated sequences crashes the C core (SEG gets nucleotides).
        ("sum statistics", From::Msa, |x| { x.sum_stats(true, 400); }),
    ]);
}
fn rps(program: EBlastProgramType, cases: &[(&str, Tune)]) {
    for (i, &(name, tune)) in cases.iter().enumerate() {
        let mut g = Rng(800 + i as u64);
        let db: Vec<Vec<u8>> = (0..25).map(|_| { let n = g.range(60, 260) as usize; random(&mut g, n, true) }).collect();
        // Queries with some domains each, more and less similar.
        let mut q: Vec<Vec<u8>> = (0..3).map(|k| (0..4).flat_map(|j| { let mut s = random(&mut g, 40, true); s.extend(mutate(&mut g, &db[5 * k + j], 0.15 * j as f64, 0.01 * j as f64, true)); s }).collect()).collect();
        if program & 1 == 0 { q = q.iter().map(|s| to_dna(&mut g, s)).collect() }
        check(name, &Spec::new(program, q, db, "F", tune), 5);
    }
}
#[test]
fn rpsblast() {
    rps(eBlastTypeRpsBlast, &[
        ("plain", |_| {}),
        ("composition 1", |x| { x.composition(1); }),
        ("one hit", |x| { x.word(0, 7.); }),
    ]);
}
#[test]
fn rpstblastn() {
    rps(eBlastTypeRpsTblastn, &[("plain", |_| {}), ("composition 1", |x| { x.composition(1); })]);
}
/// A genome with spliced genes, and reads of their transcripts.
fn reads(seed: u64, len: usize, noise: f64, paired: bool) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut g = Rng(seed);
    let rc = |s: &[u8]| s.iter().rev().map(|&c| 3 - c).collect::<Vec<u8>>();
    let (mut db, mut q) = (vec![], vec![]);
    for k in 0..4 {
        let mut genome = random(&mut g, 700, false);
        let mut rna = vec![];
        for e in 0..5 {
            let n = g.range(60, 400) as usize;
            let exon = random(&mut g, n, false);
            rna.extend(&exon);
            genome.extend(exon);
            if e < 4 { let n = g.range(80, 1500) as usize; genome.extend([2, 3]); genome.extend(random(&mut g, n, false)); genome.extend([0, 2]) }
        }
        genome.extend(random(&mut g, 500, false));
        if k % 2 == 1 { genome = rc(&genome) }
        db.push(genome);
        for i in 0..14 {
            let span = if paired { 2 * len + 60 } else { len };
            if rna.len() <= span { continue }
            let at = g.below((rna.len() - span) as u64) as usize;
            let mut a = mutate(&mut g, &rna[at..at + len], noise, noise / 4., false);
            if i % 5 == 4 { a.extend([0u8; 22]) }                              // poly-A
            if i % 7 == 6 { a.extend(encode("AGATCGGAAGAGCACACGTC", false)) }  // adapter
            q.push(if !paired && i % 2 == 1 { rc(&a) } else { a });
            if paired { let b = mutate(&mut g, &rna[at + span - len..at + span], noise, noise / 4., false); q.push(rc(&b)) }
        }
    }
    for _ in 0..4 { q.push(random(&mut g, len, false)) }
    (q, db)
}
#[test]
fn mapping() {
    let cases: &[(&str, usize, f64, bool, Tune)] = &[
        ("reads", 100, 0.01, false, |x| { x.magicblast(); }),
        ("noisy reads", 150, 0.04, false, |x| { x.magicblast(); }),
        ("long reads", 600, 0.03, false, |x| { x.magicblast(); }),
        ("pairs", 100, 0.01, true, |x| unsafe { x.magicblast(); (*x.hit).paired = 1 }),
        ("noisy pairs", 130, 0.04, true, |x| unsafe { x.magicblast(); (*x.hit).paired = 1 }),
        ("no splicing", 100, 0.02, false, |x| unsafe { x.magicblast(); (*x.hit).splice = 0; (*x.hit).longest_intron = 0 }),
        ("megablast table", 100, 0.02, false, |x| unsafe { x.magicblast(); (*x.lut).lut_type = eMBLookupTable; (*x.lut).db_filter = 0 }),
        ("megablast table, words counted", 100, 0.02, false, |x| unsafe { x.magicblast(); (*x.lut).lut_type = eMBLookupTable }),
        ("words of 16", 80, 0.02, false, |x| unsafe { x.magicblast(); (*x.lut).word_size = 16 }),
        ("words of 24", 120, 0.01, false, |x| unsafe { x.magicblast(); (*x.lut).word_size = 24 }),
        ("cutoffs", 120, 0.03, false, |x| unsafe { x.magicblast(); (*x.hit).max_edit_distance = 4; (*x.hit).cutoff_score = 40 }),
        ("cutoff by length", 120, 0.03, true, |x| unsafe { x.magicblast(); (*x.hit).cutoff_score_fun = [500, 40]; (*x.hit).paired = 1 }),
    ];
    for (i, &(name, len, noise, paired, tune)) in cases.iter().enumerate() {
        let (q, db) = reads(900 + i as u64, len, noise, paired);
        check(name, &Spec::new(eBlastTypeMapping, q, db, "m F", tune), 20);
    }
}
