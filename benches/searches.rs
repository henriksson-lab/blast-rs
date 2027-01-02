//! Whole searches, Rust against the original C, alternating. `cargo bench --bench searches [filter]`.
#[macro_use]
#[path = "../tests/common/mod.rs"]
mod common;
use blast_rs::algo::blast::core::{blast_options::*, blast_program::*};
use common::{Rng, search::*};
use std::time::Instant;

fn main() {
    let filter = std::env::args().skip(1).find(|a| !a.starts_with('-')).unwrap_or_default();
    let mut g = Rng(1);
    let mut set = |queries: usize, len: usize, subjects: usize, size: usize, protein: bool| {
        let q: Vec<Vec<u8>> = (0..queries).map(|_| random(&mut g, len, protein)).collect();
        let db = (0..subjects).map(|i| {
            let mut s = random(&mut g, size, protein);
            if i % 20 == 0 { let v = &q[i / 20 % queries]; let n = (len * 2 / 3).min(size / 2); let m = mutate(&mut g, &v[..n], 0.02 + (i % 7) as f64 * 0.08, 0.005, protein); s.splice(10..10 + m.len().min(size - 10), m); }
            s
        }).collect::<Vec<_>>();
        (q, db)
    };
    let (aq, ad) = set(1, 400, 6000, 400, true);
    let (nq, nd) = set(1, 1500, 400, 30000, false);
    let (rq, rd) = set(300, 120, 40, 60000, false);
    let (_, td) = set(1, 400, 600, 3000, false);
    let few: Vec<Vec<u8>> = ad[..300].to_vec();
    let related: Vec<Vec<u8>> = (0..600).map(|i| mutate(&mut g, &aq[0], 0.2 + 0.4 * (i % 10) as f64 / 10., 0.01, true)).collect();
    let specs: Vec<(&str, Spec)> = vec![
        ("blastp", Spec::new(eBlastTypeBlastp, aq.clone(), ad.clone(), "F", |x| { x.composition(2); })),
        ("blastp, words of 6", Spec::new(eBlastTypeBlastp, aq.clone(), ad.clone(), "F", |x| unsafe { x.lookup(false, 21., 6); (*x.lut).lut_type = eCompressedAaLookupTable; })),
        ("blastp, related sequences", Spec::new(eBlastTypeBlastp, aq.clone(), related.clone(), "F", |x| { x.composition(2); })),
        ("blastp, no composition", Spec::new(eBlastTypeBlastp, aq.clone(), related, "F", |_| {})),
        ("blastp, scores by Smith-Waterman", { let few = few.clone(); Spec::new(eBlastTypeBlastp, aq.clone(), few, "F", |x| unsafe { (*x.ext).e_prelim_gap_ext = eSmithWatermanScoreOnly; (*x.ext).e_tback_ext = eSmithWatermanTbckFull; }) }),
        ("blastp, Smith-Waterman", { let few = few.clone(); Spec::new(eBlastTypeBlastp, aq.clone(), few, "F", |x| unsafe { x.composition(2); (*x.ext).e_tback_ext = eSmithWatermanTbck; }) }),
        ("blastx", Spec::new(eBlastTypeBlastx, nq.clone(), ad.clone(), "F", |_| {})),
        ("tblastn", Spec::new(eBlastTypeTblastn, aq.clone(), td, "F", |_| {})),
        ("psiblast", Spec::new(eBlastTypePsiBlast, aq, ad, "F", |_| {})),
        ("blastn", Spec::new(eBlastTypeBlastn, nq.clone(), nd.clone(), "F", |x| { x.blastn(); })),
        ("blastn, words of 7", Spec::new(eBlastTypeBlastn, nq.clone(), nd.clone(), "F", |x| { x.blastn().lookup(false, 0., 7); })),
        ("megablast", Spec::new(eBlastTypeBlastn, nq.clone(), nd.clone(), "F", |x| { x.megablast(); })),
        ("discontiguous megablast", Spec::new(eBlastTypeBlastn, nq, nd, "F", |x| { x.discontiguous(11, 18, 0); })),
        ("magicblast", Spec::new(eBlastTypeMapping, rq, rd, "m F", |x| { x.magicblast(); })),
    ];
    for (name, spec) in &specs {
        if !name.contains(&filter) { continue }
        let time = |s: Side| { let t = Instant::now(); let o = search(s, spec); (t.elapsed().as_secs_f64(), o) };
        let ((_, a), (_, b)) = (time(Side::C), time(Side::Rust));
        assert!(a == b, "{name}: results differ");
        let (mut tc, mut tr) = (vec![], vec![]);
        let begin = Instant::now();
        while tc.len() < 7 || begin.elapsed().as_secs_f64() < 4. && tc.len() < 101 {
            if tc.len() % 2 == 0 { tc.push(time(Side::C).0); tr.push(time(Side::Rust).0) } else { tr.push(time(Side::Rust).0); tc.push(time(Side::C).0) }
        }
        tc.sort_by(f64::total_cmp); tr.sort_by(f64::total_cmp);
        let (c, r) = (tc[tc.len() / 2], tr[tr.len() / 2]);
        println!("{name:28} C {:8.1} ms   Rust {:8.1} ms   Rust/C median {:.3}  best {:.3}   {} lines", c * 1e3, r * 1e3, r / c, tr[0] / tc[0], a.lines().count());
    }
}
