//! What the functions that print parameters write. A process of its own, as stdout and stderr are redirected.
#![allow(clippy::missing_transmute_annotations)]
#[macro_use]
mod common;
use blast_rs::algo::blast::core::blast_program::*;
use common::{Rng, search::*};
use std::ffi::CString;
use std::fmt::Write;
use std::ptr::null_mut;
#[track_caller]
fn both(name: &str, f: impl Fn(Side, &mut String)) {
    let run = |s: Side| { let mut o = String::new(); f(s, &mut o); o };
    let (c, r) = common::traced(name, || run(Side::C), || run(Side::Rust));
    for (i, (a, b)) in c.lines().zip(r.lines()).enumerate() { assert_eq!(a, b, "{name}: line {i}") }
    assert_eq!(c.len(), r.len(), "{name}");
    assert!(!c.is_empty(), "{name}: nothing compared");
}
macro_rules! say { ($o:expr, $($t:tt)*) => { writeln!($o, $($t)*).unwrap() } }
#[test]
fn printed_parameters() {
    // The functions write to stdout or stderr: both are sent to a file while they run.
    both("parameters", |s, o| unsafe {
        use blast_rs::algo::blast::core::blast_parameters::*;
        let mut g = Rng(1);
        let q = vec![random(&mut g, 100, true), random(&mut g, 80, true)];
        let (blk, info) = setup_queries(s, eBlastTypeBlastp, &q);
        let path = std::env::temp_dir().join(format!("blast-print-{}-{s:?}", std::process::id()));
        let c = CString::new(path.to_str().unwrap()).unwrap();
        let mut x = Opts { lut: null_mut(), qsup: null_mut(), word: null_mut(), ext: null_mut(), hit: null_mut(), score: null_mut(), eff: null_mut(), psi: null_mut(), db: null_mut(), side: s, program: 3 };
        k!(s, blast_init_default_options(3, own(&mut x.lut), own(&mut x.qsup), own(&mut x.word), own(&mut x.ext), own(&mut x.hit), own(&mut x.score), own(&mut x.eff), own(&mut x.psi), own(&mut x.db)));
        let cut: Vec<_> = (0..2).map(|i| BlastUngappedCutoffs { cutoff_score: 40 + i, x_dropoff: 16, ..Default::default() }).collect();
        let gc: Vec<_> = (0..2).map(|i| BlastGappedCutoffs { cutoff_score: 50 + i, cutoff_score_max: 60 }).collect();
        let mut w = BlastInitialWordParameters { options: x.word, x_dropoff_max: 16, cutoff_score_min: 40, cutoffs: cut[..].into(), container_type: 0, nucl_score_table: [0; 256], matrix_only_scoring: 0, ungapped_extension: 0 };
        let mut h = BlastHitSavingParameters { options: x.hit, cutoff_score_min: 50, cutoffs: gc[..].into(), link_hsp_params: None, restricted_align: 0, do_sum_stats: 0, mask_level: 0, low_score: None, prelim_evalue: 0.0 };
        let mut e = BlastExtensionParameters { options: x.ext, gap_x_dropoff: 38, gap_x_dropoff_final: 64 };
        let mut p = BlastScoringParameters { options: x.score, reward: 0, penalty: 0, gap_open: 11, gap_extend: 1, shift_pen: 0, scale_factor: 1.5 };
        libc::fflush(null_mut());
        let fd = libc::open(c.as_ptr(), libc::O_CREAT | libc::O_TRUNC | libc::O_RDWR, 0o600);
        let kept = [libc::dup(1), libc::dup(2)];
        libc::dup2(fd, 1); libc::dup2(fd, 2);
        k!(s, print_blast_scoring_parameters(&mut p));
        k!(s, print_all_parameters(&mut h, &mut e, &mut w, info));
        libc::fflush(null_mut());
        libc::dup2(kept[0], 1); libc::dup2(kept[1], 2);
        for f in [fd, kept[0], kept[1]] { libc::close(f); }
        let t = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        say!(o, "{}", t.lines().filter(|l| l.contains("lambda") || !l.contains("0x")).collect::<Vec<_>>().join("\n"));
        k!(s, blast_sequence_blk_free(blk)); k!(s, blast_query_info_free(info));
    });
}
