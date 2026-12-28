//! Searches that environment variables change. One test, so nothing else sees the variables.
mod common;
use blast_rs::algo::blast::core::blast_program::*;
use common::{Rng, search::*};

#[test]
fn environment() {
    let mut g = Rng(77);
    let genome: Vec<Vec<u8>> = (0..3).map(|_| random(&mut g, 6000, false)).collect();
    let mut reads = vec![];
    for i in 0..60 {
        // Two exons, the second often shorter than a word of the main table.
        let (d, at) = (&genome[i % 3], g.below(2500) as usize);
        let far = at + 100 + g.range(200, 2500) as usize;
        let short = 14 + i % 30;
        let mut r = mutate(&mut g, &d[at..at + 80], 0.01, 0.003, false);
        r.extend(mutate(&mut g, &d[far..far + short], 0.01, 0., false));
        reads.push(r);
    }
    let map = |name: &str, tune: fn(&mut Opts), q: &Vec<Vec<u8>>| {
        let o = compare(name, &Spec::new(eBlastTypeMapping, q.clone(), genome.clone(), "m F", tune));
        println!("  {name}: {} alignments", o.matches("  hsp ").count());
        assert!(o.matches("  hsp ").count() > 20);
    };
    let many: Vec<Vec<u8>> = reads.iter().cycle().take(1200).cloned().collect();
    map("many reads", |x| { x.magicblast(); }, &many);
    for var in ["MAPPER_ANCHOR", "MAPPER_USE_SMALL_WORDS", "MAPPER_NO_OVERLAPPED_HSP_MERGE", "MAPPER_NO_GAP_SHIFT", "MAPPER_NO_PRUNNING"] {
        unsafe { std::env::set_var(var, "1") }
        map(var, |x| { x.magicblast(); }, &reads);
        map(var, |x| unsafe { x.magicblast(); (*x.hit).longest_intron = 3000 }, &reads);
        unsafe { std::env::remove_var(var) }
    }
    unsafe { std::env::set_var("ADAPTIVE_CBS", "1") }
    let q = random(&mut g, 200, true);
    let db: Vec<Vec<u8>> = (0..900).map(|k| mutate(&mut g, &q, 0.1 + 0.8 * (k % 90) as f64 / 90., 0.01, true)).collect();
    let o = compare("ADAPTIVE_CBS", &Spec::new(eBlastTypeBlastp, vec![q], db, "F", |x| { x.composition(2).hits(10., 20, 0, 0); }));
    println!("  ADAPTIVE_CBS: {} alignments", o.matches("  hsp ").count());
    unsafe { std::env::remove_var("ADAPTIVE_CBS"); std::env::set_var("OLD_FSC", "1") }
    let q = random(&mut g, 200, true);
    let db: Vec<Vec<u8>> = (0..40).map(|k| mutate(&mut g, &q, 0.1 + 0.02 * k as f64, 0.01, true)).collect();
    compare("OLD_FSC", &Spec::new(eBlastTypeBlastp, vec![q], db, "F", |_| {}));
}
