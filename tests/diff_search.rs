//! Whole searches on both cores.
mod common;
use blast_rs::algo::blast::core::{blast_options::*, blast_program::*};
use common::{Rng, search::*};

fn data(seed: u64, protein_q: bool, protein_db: bool) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut g = Rng(seed);
    let coding = protein_q || protein_db;
    let base: Vec<Vec<u8>> = (0..3).map(|i| random(&mut g, if coding { 180 + 90 * i } else { 500 + 400 * i }, coding)).collect();
    let mut db = vec![];
    for b in &base {
        for k in 0..12 { let r = k as f64 / 12.; let mut s = random(&mut g, 30, coding); s.extend(mutate(&mut g, b, if coding { 0.75 * r } else { 0.25 * r }, 0.03 * r, coding)); s.extend(random(&mut g, 40, coding)); db.push(s) }
    }
    for _ in 0..40 { let n = g.range(40, 900) as usize; db.push(random(&mut g, n, coding)) }
    let q: Vec<Vec<u8>> = if coding && !protein_q { base.iter().map(|b| to_dna(&mut g, b)).collect() } else { base };
    let db = if coding && !protein_db { db.iter().map(|b| to_dna(&mut g, b)).collect() } else { db };
    (q, db)
}
fn spec(program: EBlastProgramType, seed: u64, filter: &'static str, tune: fn(&mut Opts)) -> Spec {
    let (queries, db) = data(seed, program & 1 != 0, program & 2 != 0);
    Spec { program, queries, db, filter, tune }
}

/// Both sides agreed; a search without alignments would prove little.
fn report(o: String) {
    let (hits, gaps) = (o.matches("  hsp ").count(), o.lines().filter(|l| l.starts_with("  hsp") && (l.contains(" 0x") || l.contains(" 6x"))).count());
    println!("{hits} alignments, {gaps} with gaps");
    if std::env::var_os("SHOW").is_some() { println!("{o}") }
    assert!(hits > 5, "too few alignments\n{o}");
}

#[test]
fn blastp() {
    let all: [(&str, &'static str, fn(&mut Opts)); 5] = [
        ("plain", "F", |_| {}),
        ("seg", "L;", |_| {}),
        ("masked at hash", "m L;", |_| {}),
        ("composition 2", "F", |x| unsafe { (*x.ext).composition_based_stats = 2 }),
        ("ungapped", "F", |x| unsafe { (*x.score).gapped_calculation = 0 }),
    ];
    for (n, f, t) in all { report(compare(n, &spec(eBlastTypeBlastp, 1, f, t))) }
}
#[test]
fn blastn() { report(compare("blastn", &spec(eBlastTypeBlastn, 2, "F", |_| {}))); }
#[test]
fn blastx() { report(compare("blastx", &spec(eBlastTypeBlastx, 3, "F", |_| {}))); }
#[test]
fn tblastn() { report(compare("tblastn", &spec(eBlastTypeTblastn, 4, "F", |_| {}))); }
#[test]
fn tblastx() { report(compare("tblastx", &spec(eBlastTypeTblastx, 5, "F", |x| unsafe { (*x.score).gapped_calculation = 0 }))); }
