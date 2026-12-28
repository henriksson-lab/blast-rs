//! Whole searches on both cores, over the options that change which code runs.
mod common;
use blast_rs::algo::blast::core::{blast_options::*, blast_program::*};
use common::{Rng, search::*};

type Tune = fn(&mut Opts);

fn data(seed: u64, protein_q: bool, protein_db: bool, big: bool) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut g = Rng(seed);
    let coding = protein_q || protein_db;
    let base: Vec<Vec<u8>> = (0..3).map(|i| { let mut s = random(&mut g, (if coding { 150 + 90 * i } else { 500 + 400 * i }) * if big { 12 } else { 1 }, coding);
        let (r, at) = (random(&mut g, 2, coding), s.len() / 2);          // something to filter
        for k in 0..36 { s[at + k] = r[k % 2] }
        s }).collect();
    let mut db = vec![];
    for b in &base {
        for k in 0..if big { 5 } else { 12 } {
            let r = k as f64 / if big { 5. } else { 12. };
            let mut s = random(&mut g, 30, coding);
            s.extend(mutate(&mut g, b, if coding { 0.75 * r } else { 0.25 * r }, 0.03 * r, coding));
            s.extend(random(&mut g, 40, coding));
            if k % 4 == 1 { let l = b.len(); s.extend(mutate(&mut g, &b[l / 3..2 * l / 3], 0.1, 0.01, coding)) } // two HSPs
            if k % 4 == 2 && !coding { s = s.iter().rev().map(|&c| if c < 4 { 3 - c } else { c }).collect() }
            db.push(s)
        }
    }
    for _ in 0..30 { let n = g.range(40, 900) as usize; db.push(random(&mut g, n, coding)) }
    let q: Vec<Vec<u8>> = if coding && !protein_q { base.iter().map(|b| to_dna(&mut g, b)).collect() } else { base };
    let db = if coding && !protein_db { db.iter().map(|b| to_dna(&mut g, b)).collect() } else { db };
    (q, db)
}

fn run(program: EBlastProgramType, big: bool, cases: &[(&str, &'static str, Tune)]) {
    for (i, &(name, filter, tune)) in cases.iter().enumerate() {
        let (queries, db) = data(100 * program as u64 + i as u64 + 1, program & 1 != 0, program & 2 != 0, big);
        let o = compare(name, &Spec::new(program, queries, db, filter, tune));
        // Both sides agreed; a search without alignments would prove little.
        let (hits, gaps) = (o.matches("  hsp ").count(), o.lines().filter(|l| l.starts_with("  hsp") && (l.contains(" 0x") || l.contains(" 6x"))).count());
        println!("  {name}: {hits} alignments, {gaps} with gaps");
        if std::env::var_os("SHOW").is_some() { println!("{o}") }
        assert!(hits as i32 > if name.contains("culling") || name.contains("best hit") { 2 } else if name == "complexity adjusted" { -1 } else { 5 }, "{name}: too few alignments\n{o}");
    }
}

#[test]
fn blastp() {
    run(eBlastTypeBlastp, false, &[
        ("plain", "F", |_| {}),
        ("seg", "L;", |_| {}),
        ("masked at hash", "m L;", |_| {}),
        ("ungapped", "F", |x| { x.ungapped(); }),
        ("one hit", "F", |x| { x.word(0, 7.); }),
        ("words of 2", "F", |x| { x.lookup(false, 0., 2); }),
        ("words of 6", "F", |x| { x.lookup(false, 21., 6); }),
        ("words of 7", "F", |x| { x.lookup(false, 21., 7); }),
        ("words of 5", "F", |x| { x.lookup(false, 19.3, 5); }),
        ("sum statistics", "F", |x| { x.sum_stats(true, 0); }),
        ("score cutoff", "F", |x| unsafe { (*x.hit).cutoff_score = 60 }),
        ("few hits", "F", |x| { x.hits(10., 3, 0, 0); }),
        ("strict", "F", |x| unsafe { x.hits(1e-3, 500, 0, 50); (*x.hit).percent_identity = 40.; (*x.hit).query_cov_hsp_perc = 30.; (*x.hit).max_hsps_per_subject = 1; (*x.hit).min_hit_length = 20 }),
    ]);
}
#[test]
fn blastp_matrices() {
    run(eBlastTypeBlastp, false, &[
        ("BLOSUM45", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM45"), 14, 2); }),
        ("BLOSUM50", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM50"), 13, 2); }),
        ("BLOSUM80", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM80"), 10, 1); }),
        ("BLOSUM90", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM90"), 10, 1); }),
        ("PAM30", "F", |x| { x.scores(false, 0, 0, Some(c"PAM30"), 9, 1); }),
        ("PAM70", "F", |x| { x.scores(false, 0, 0, Some(c"PAM70"), 10, 1); }),
        ("PAM250", "F", |x| { x.scores(false, 0, 0, Some(c"PAM250"), 14, 2); }),
        ("BLOSUM62 9 2", "F", |x| { x.scores(false, 0, 0, Some(c"BLOSUM62"), 9, 2); }),
        ("IDENTITY", "F", |x| { x.scores(false, 0, 0, Some(c"IDENTITY"), 15, 2); }),
    ]);
}
#[test]
fn blastp_filters() {
    run(eBlastTypeBlastp, false, &[
        ("culling", "F", |x| { x.culling(1); }),
        ("culling 3", "F", |x| { x.culling(3); }),
        ("best hit", "F", |x| { x.best_hit(0.1, 0.1); }),
        ("subject best hit", "F", |x| { x.subject_best_hit(); }),
        ("culling old", "F", |x| { x.hits(10., 500, 2, 0); }),
    ]);
}
#[test]
fn blastp_composition() {
    run(eBlastTypeBlastp, false, &[
        ("composition 1", "F", |x| { x.composition(1); }),
        ("composition 2", "F", |x| { x.composition(2); }),
        ("composition 3", "F", |x| { x.composition(3); }),
        ("composition 2, words of 6", "F", |x| { x.composition(2).lookup(false, 21., 6); }),
        ("composition 2 sum statistics", "F", |x| { x.composition(2).sum_stats(true, 0); }),
        ("composition 2 unified p", "F", |x| unsafe { x.composition(2); (*x.ext).unified_p = 1 }),
        ("composition 1 BLOSUM45", "F", |x| { x.composition(1).scores(false, 0, 0, Some(c"BLOSUM45"), 14, 2); }),
        ("composition 2 PAM70", "F", |x| { x.composition(2).scores(false, 0, 0, Some(c"PAM70"), 10, 1); }),
        ("composition 2 culling", "F", |x| { x.composition(2).culling(1); }),
        ("composition 2 few hits", "F", |x| { x.composition(2).hits(10., 3, 0, 0); }),
    ]);
}
#[test]
fn blastp_smith_waterman() {
    run(eBlastTypeBlastp, false, &[
        ("traceback", "F", |x| unsafe { (*x.ext).e_tback_ext = eSmithWatermanTbck; x.composition(1); }),
        ("traceback, matrix adjusted", "F", |x| unsafe { (*x.ext).e_tback_ext = eSmithWatermanTbck; x.composition(2); }),
        ("everywhere", "F", |x| unsafe { (*x.ext).e_prelim_gap_ext = eSmithWatermanScoreOnly; (*x.ext).e_tback_ext = eSmithWatermanTbckFull }),
    ]);
}
#[test]
fn blastp_large() {
    run(eBlastTypeBlastp, true, &[
        ("plain", "F", |_| {}),
        ("words of 6", "L;", |x| { x.lookup(false, 21., 6); }),
        ("composition 2", "F", |x| { x.composition(2); }),
    ]);
}
#[test]
fn blastn() {
    run(eBlastTypeBlastn, false, &[
        ("defaults of the core", "F", |_| {}),
        ("blastn", "F", |x| { x.blastn(); }),
        ("dust", "D", |x| { x.blastn(); }),
        ("masked at hash", "m D", |x| { x.blastn(); }),
        ("words of 4", "F", |x| { x.blastn().lookup(false, 0., 4); }),
        ("words of 5", "F", |x| { x.blastn().lookup(false, 0., 5); }),
        ("words of 6", "F", |x| { x.blastn().lookup(false, 0., 6); }),
        ("words of 7", "F", |x| { x.blastn().lookup(false, 0., 7); }),
        ("words of 8", "F", |x| { x.blastn().lookup(false, 0., 8); }),
        ("words of 9", "F", |x| { x.blastn().lookup(false, 0., 9); }),
        ("words of 10", "F", |x| { x.blastn().lookup(false, 0., 10); }),
        ("words of 12", "F", |x| { x.blastn().lookup(false, 0., 12); }),
        ("words of 13", "F", |x| { x.blastn().lookup(false, 0., 13); }),
        ("words of 16", "F", |x| { x.blastn().lookup(false, 0., 16); }),
        ("two hits", "F", |x| { x.blastn().word(40, 20.); }),
        ("ungapped", "F", |x| { x.blastn().ungapped(); }),
        ("1 -1", "F", |x| { x.blastn().scores(false, -1, 1, None, 3, 2); }),
        ("1 -4", "F", |x| { x.blastn().scores(false, -4, 1, None, 2, 2); }),
        ("5 -4", "F", |x| { x.blastn().scores(false, -4, 5, None, 25, 10); }),
        ("sum statistics", "F", |x| { x.blastn().sum_stats(true, 0); }),
        ("low scores", "F", |x| unsafe { x.blastn(); (*x.hit).low_score_perc = 0.6 }),
        ("complexity adjusted", "F", |x| unsafe { x.blastn(); (*x.score).complexity_adjusted_scoring = 1; x.hits(1e9, 500, 0, 0); }),
        ("diagonal hash", "F", |x| unsafe { x.blastn(); (*x.hit).percent_identity = 80. }),
    ]);
}
#[test]
fn megablast() {
    run(eBlastTypeBlastn, false, &[
        ("greedy", "F", |x| { x.megablast(); }),
        ("greedy affine", "F", |x| { x.megablast().scores(true, -2, 1, None, 2, 1); }),
        ("greedy, words of 16", "F", |x| { x.megablast().lookup(true, 0., 16); }),
        ("greedy, final dynamic", "F", |x| unsafe { x.megablast(); (*x.ext).e_tback_ext = eDynProgTbck }),
        ("greedy few hits", "F", |x| { x.megablast().hits(10., 3, 0, 0); }),
        ("min diagonal separation", "F", |x| { x.megablast().hits(10., 500, 0, 6); }),
        ("culling", "F", |x| { x.megablast().culling(1); }),
        ("best hit", "F", |x| { x.megablast().best_hit(0.1, 0.1); }),
        ("subject best hit", "F", |x| { x.megablast().subject_best_hit(); }),
    ]);
}
#[test]
fn blastn_large_tables() {
    run(eBlastTypeBlastn, true, &[
        ("words of 7", "F", |x| { x.blastn().lookup(false, 0., 7); }),
        ("words of 8", "F", |x| { x.blastn().lookup(false, 0., 8); }),
        ("words of 9", "F", |x| { x.blastn().lookup(false, 0., 9); }),
        ("words of 10", "F", |x| { x.blastn().lookup(false, 0., 10); }),
        ("words of 11", "F", |x| { x.blastn(); }),
        ("words of 12", "F", |x| { x.blastn().lookup(false, 0., 12); }),
        ("words of 13", "F", |x| { x.blastn().lookup(true, 0., 13); }),
        ("words of 14", "F", |x| { x.blastn().lookup(true, 0., 14); }),
        ("words of 15", "F", |x| { x.blastn().lookup(true, 0., 15); }),
        ("words of 16", "F", |x| { x.blastn().lookup(true, 0., 16); }),
        ("words of 18", "F", |x| { x.blastn().lookup(true, 0., 18); }),
        ("words of 28", "F", |x| { x.megablast(); }),
        ("masked at hash", "m D", |x| { x.megablast(); }),
        ("two hits", "F", |x| { x.blastn().word(40, 20.); }),
    ]);
}
#[test]
fn discontiguous_megablast() {
    run(eBlastTypeBlastn, false, &[
        ("11 of 16 coding", "F", |x| { x.discontiguous(11, 16, 0); }),
        ("11 of 16 optimal", "F", |x| { x.discontiguous(11, 16, 1); }),
        ("11 of 16 both", "F", |x| { x.discontiguous(11, 16, 2); }),
        ("12 of 16 coding", "F", |x| { x.discontiguous(12, 16, 0); }),
        ("12 of 16 optimal", "F", |x| { x.discontiguous(12, 16, 1); }),
        ("12 of 16 both", "F", |x| { x.discontiguous(12, 16, 2); }),
        ("11 of 18 coding", "F", |x| { x.discontiguous(11, 18, 0); }),
        ("11 of 18 optimal", "F", |x| { x.discontiguous(11, 18, 1); }),
        ("11 of 18 both", "F", |x| { x.discontiguous(11, 18, 2); }),
        ("12 of 18 coding", "F", |x| { x.discontiguous(12, 18, 0); }),
        ("12 of 18 optimal", "F", |x| { x.discontiguous(12, 18, 1); }),
        ("12 of 18 both", "F", |x| { x.discontiguous(12, 18, 2); }),
        ("11 of 21 coding", "F", |x| { x.discontiguous(11, 21, 0); }),
        ("11 of 21 optimal", "F", |x| { x.discontiguous(11, 21, 1); }),
        ("11 of 21 both", "F", |x| { x.discontiguous(11, 21, 2); }),
        ("12 of 21 coding", "F", |x| { x.discontiguous(12, 21, 0); }),
        ("12 of 21 optimal", "F", |x| { x.discontiguous(12, 21, 1); }),
        ("12 of 21 both", "F", |x| { x.discontiguous(12, 21, 2); }),
        ("one hit", "F", |x| { x.discontiguous(11, 18, 0).word(0, 20.); }),
    ]);
}
#[test]
fn blastx() {
    run(eBlastTypeBlastx, false, &[
        ("plain", "F", |_| {}),
        ("seg", "L;", |_| {}),
        ("sum statistics", "F", |x| { x.sum_stats(true, 0); }),
        ("introns", "F", |x| { x.sum_stats(true, 300); }),
        ("composition 2", "F", |x| { x.composition(2); }),
        ("ungapped", "F", |x| { x.ungapped(); }),
        ("words of 6", "F", |x| { x.lookup(false, 21., 6); }),
    ]);
}
#[test]
fn blastx_out_of_frame() {
    run(eBlastTypeBlastx, false, &[("out of frame", "F", |x| unsafe { (*x.score).is_ooframe = 1; (*x.score).shift_pen = 15 })]);
}
#[test]
fn tblastn() {
    run(eBlastTypeTblastn, false, &[
        ("plain", "F", |_| {}),
        ("sum statistics", "F", |x| { x.sum_stats(true, 0); }),
        ("introns", "F", |x| { x.sum_stats(true, 300); }),
        ("composition 1", "F", |x| { x.composition(1); }),
        ("composition 2", "F", |x| { x.composition(2); }),
        ("composition 2 introns", "F", |x| { x.composition(2).sum_stats(true, 300); }),
        ("smith-waterman", "F", |x| unsafe { (*x.ext).e_tback_ext = eSmithWatermanTbck; x.composition(2); }),
        ("ungapped", "F", |x| { x.ungapped(); }),
        ("words of 6", "F", |x| { x.lookup(false, 21., 6); }),
    ]);
}
#[test]
fn tblastn_out_of_frame() {
    run(eBlastTypeTblastn, false, &[("out of frame", "F", |x| unsafe { (*x.score).is_ooframe = 1; (*x.score).shift_pen = 15 })]);
}
#[test]
fn tblastx() {
    run(eBlastTypeTblastx, false, &[("plain", "F", |x| { x.ungapped(); }), ("seg", "L;", |x| { x.ungapped(); })]);
}
