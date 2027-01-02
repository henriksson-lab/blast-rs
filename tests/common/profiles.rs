//! Position-specific matrices, RPS databases and the output of the mapper, for the search driver.
#![allow(dead_code)]
use blast_rs::algo::blast::core::c_array::{CArray, Shared};
use super::blocks::CPsiMatrix;
use super::messages::Messages;
use super::{Rng, search::*};
use crate::{c_fn, f};
use blast_rs::algo::blast::composition_adjustment::nlm_linear_algebra::Nlm_DenseMatrix;
use blast_rs::algo::blast::core::{blast_aalookup::*, blast_options::*, blast_program::*, blast_psi::*, blast_rps::*, blast_stat::*};
use blast_rs::algo::blast::core::blast_def::BlastSeqLoc;
use std::ffi::c_void;
use std::fmt::Write;
use std::ptr::null_mut;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum From { Msa, Cdd, Ratios }

/// `rows` relatives of `q`, column by column: (letter, aligned). Row 0 is the query.
fn alignment(g: &mut Rng, q: &[u8], rows: usize) -> Vec<Vec<(u8, bool)>> {
    let mut v = vec![q.iter().map(|&c| (c, true)).collect::<Vec<_>>()];
    for k in 1..=rows {
        let (a, b) = if k % 3 == 0 { (g.below(q.len() as u64 / 3) as usize, q.len() - g.below(q.len() as u64 / 3) as usize) } else { (0, q.len()) };
        let sub = 0.8 * k as f64 / rows as f64;
        let mut gap = 0;
        v.push(q.iter().enumerate().map(|(i, &c)| {
            if i < a || i >= b { return (0, false) }
            if gap == 0 && i > a && i + 10 < b && g.unit() < 0.01 { gap = g.range(1, 9) }
            if gap > 0 { gap -= 1; return (0, true) }
            (if g.unit() < sub { random(g, 1, true)[0] } else { c }, true)
        }).collect());
    }
    if rows > 4 { v[4] = v[0].clone() }                              // a duplicate to purge
    v
}

pub struct Profile { pub pssm: Vec<Vec<i32>>, pub ratios: Vec<Vec<f64>>, pub kappa: f64, pub text: String }

/// The structures of blast_psi.h, for NCBI's side.
mod c {
    use super::{BlastScoreBlk, PSIBlastOptions, PSIDiagnosticsRequest, PSIMsaCell, PSIMsaDimensions};
    #[repr(C)]
    pub struct Msa { pub dimensions: *mut PSIMsaDimensions, pub data: *mut *mut PSIMsaCell }
    #[repr(C)]
    pub struct CdMsaCellData { pub wfreqs: *const f64, pub iobsr: f64 }
    #[repr(C)]
    pub struct CdMsaCell { pub is_aligned: u8, pub data: *const CdMsaCellData }
    #[repr(C)]
    pub struct CdMsa { pub query: *const u8, pub dimensions: *mut PSIMsaDimensions, pub msa: *mut *mut CdMsaCell }
    #[repr(C)]
    pub struct Matrix { pub ncols: u32, pub nrows: u32, pub pssm: *mut *mut i32, pub karlin: [f64; 6] }
    #[repr(C)]
    pub struct Response {
        pub information_content: *mut f64, pub residue_freqs: *mut *mut u32, pub weighted_residue_freqs: *mut *mut f64, pub frequency_ratios: *mut *mut f64,
        pub gapless_column_weights: *mut f64, pub sigma: *mut f64, pub interval_sizes: *mut u32, pub num_matching_seqs: *mut u32,
        pub query_length: u32, pub alphabet_size: u32, pub independent_observations: *mut f64,
    }
    pub type Create<T> = unsafe extern "C-unwind" fn(*const T, *const PSIBlastOptions, *mut BlastScoreBlk, *const PSIDiagnosticsRequest, *mut *mut Matrix, *mut *mut Response) -> i32;
}

/// What the engine returns, of either side.
struct Made { pssm: Vec<Vec<i32>>, karlin: [f64; 6], diagnostics: Option<PSIDiagnosticsResponse> }

fn dense<T: Copy + Default>(rows: &[Vec<T>], ncols: usize) -> Nlm_DenseMatrix<T> {
    let mut m = Nlm_DenseMatrix::new(rows.len() as i32, ncols as i32);
    for (to, from) in m.rows_mut().into_iter().zip(rows) { to.copy_from_slice(from) }
    m
}

/// Takes a matrix and its diagnostics from NCBI's side, and frees them.
unsafe fn take(m: *mut c::Matrix, d: *mut c::Response) -> Made {
    unsafe {
        unsafe fn rows<T: Copy>(p: *mut *mut T, n: u32, aa: u32) -> Vec<Vec<T>> { unsafe { (0..n as usize).map(|i| std::slice::from_raw_parts(*p.add(i), aa as usize).to_vec()).collect() } }
        let x = &*m;
        let (n, aa) = (x.ncols, x.nrows);
        let made = Made {
            pssm: rows(x.pssm, n, aa),
            karlin: x.karlin,
            diagnostics: d.as_ref().map(|y| {
                assert_eq!((y.query_length, y.alphabet_size), (n, aa));
                let v = |p: *mut f64| (!p.is_null()).then(|| std::slice::from_raw_parts(p, n as usize).to_vec());
                let u = |p: *mut u32| (!p.is_null()).then(|| std::slice::from_raw_parts(p, n as usize).to_vec());
                let r = |p: *mut *mut f64| (!p.is_null()).then(|| dense(&rows(p, n, aa), aa as usize));
                PSIDiagnosticsResponse {
                    information_content: v(y.information_content), residue_freqs: (!y.residue_freqs.is_null()).then(|| dense(&rows(y.residue_freqs, n, aa), aa as usize)),
                    weighted_residue_freqs: r(y.weighted_residue_freqs), frequency_ratios: r(y.frequency_ratios), gapless_column_weights: v(y.gapless_column_weights), sigma: v(y.sigma),
                    interval_sizes: u(y.interval_sizes), num_matching_seqs: u(y.num_matching_seqs), query_length: n, alphabet_size: aa, independent_observations: v(y.independent_observations),
                }
            }),
        };
        c_fn!(oracle_blast_psi__PSIMatrixFree: unsafe extern "C-unwind" fn(*mut c::Matrix) -> *mut c::Matrix)(m);
        c_fn!(oracle_blast_psi__PSIDiagnosticsResponseFree: unsafe extern "C-unwind" fn(*mut c::Response) -> *mut c::Response)(d);
        made
    }
}

fn made((m, diagnostics): (PSIMatrix, Option<PSIDiagnosticsResponse>)) -> Made {
    Made { pssm: m.pssm.rows().into_iter().map(|r| r.to_vec()).collect(), karlin: [m.lambda, m.kappa, m.h, m.ung_lambda, m.ung_kappa, m.ung_h], diagnostics }
}

/// Makes the matrix of `q` from generated relatives by one of the three routes.
pub unsafe fn profile(side: Side, q: &[u8], seed: u64, rows: usize, from: From, sbp: *mut BlastScoreBlk, opt: *mut PSIBlastOptions) -> Profile {
    unsafe {
        let mut g = Rng(seed);
        let al = alignment(&mut g, q, rows);
        let n = q.len();
        let aa = (*sbp).alphabet_size as usize;
        let mut o = String::new();
        let (mut m, mut d): (*mut c::Matrix, *mut c::Response) = (null_mut(), null_mut());
        let mut req = match side {
            Side::Rust => psi_diagnostics_request_new_ex(1),
            Side::C => {
                let p = c_fn!(oracle_blast_psi__PSIDiagnosticsRequestNewEx: unsafe extern "C-unwind" fn(u8) -> *mut PSIDiagnosticsRequest)(1);
                let req = *p;
                c_fn!(oracle_blast_psi__PSIDiagnosticsRequestFree: unsafe extern "C-unwind" fn(*mut PSIDiagnosticsRequest) -> *mut PSIDiagnosticsRequest)(p);
                req
            }
        };
        req.residue_frequencies = (from == From::Msa) as u8;
        req.frequency_ratios = 1;
        let mut dims = PSIMsaDimensions { query_length: n as u32, num_seqs: rows as u32 };
        let mut result = if from == From::Cdd {
            let mut freq: Vec<Vec<f64>> = vec![];
            for r in &al[1..] {
                for &(c, _) in r {
                    let mut v = vec![0.; aa];
                    v[if c == 0 { 1 } else { c as usize }] += 0.75;
                    for _ in 0..5 { v[random(&mut g, 1, true)[0] as usize] += 0.05 }
                    freq.push(v)
                }
            }
            let data: Vec<PSICdMsaCellData> = freq.iter().map(|v| PSICdMsaCellData { wfreqs: v, iobsr: 1. + 12. * g.unit() }).collect();
            let aligned = |i: usize| { let (c, a) = al[1 + i / n][i % n]; (a && c != 0) as u8 };
            match side {
                Side::Rust => {
                    let mut msa = Nlm_DenseMatrix::new(rows as i32, n as i32);
                    for (i, cell) in msa.data_mut().iter_mut().enumerate() { *cell = PSICdMsaCell { is_aligned: aligned(i), data: Some(data[i]) } }
                    psi_create_pssm_from_cdd(&PSICdMsa { query: q, dimensions: dims, msa }, &*opt, &mut *sbp, Some(&req)).map(made)
                }
                Side::C => {
                    let data: Vec<c::CdMsaCellData> = data.iter().map(|d| c::CdMsaCellData { wfreqs: d.wfreqs.as_ptr(), iobsr: d.iobsr }).collect();
                    let mut cells: Vec<c::CdMsaCell> = data.iter().enumerate().map(|(i, x)| c::CdMsaCell { is_aligned: aligned(i), data: x }).collect();
                    let mut msa: Vec<*mut c::CdMsaCell> = (0..rows).map(|k| cells.as_mut_ptr().add(k * n)).collect();
                    let cd = c::CdMsa { query: q.as_ptr(), dimensions: &mut dims, msa: msa.as_mut_ptr() };
                    match c_fn!(oracle_blast_psi__PSICreatePssmFromCDD: c::Create<c::CdMsa>)(&cd, opt, sbp, &req, &mut m, &mut d) { 0 => Ok(take(m, d)), st => Err(st) }
                }
            }
        } else {
            let cell = |&(c, a): &(u8, bool)| PSIMsaCell { letter: c, is_aligned: a as u8 };
            match side {
                Side::Rust => {
                    let mut msa = psi_msa_new(&dims);
                    for (k, r) in al.iter().enumerate() { for (i, c) in r.iter().enumerate() { msa.data[k][i] = cell(c) } }
                    let r = psi_create_pssm_with_diagnostics(&msa, &*opt, &mut *sbp, Some(&req)).map(made);
                    let again = psi_create_pssm(&msa, &*opt, &mut *sbp);
                    writeln!(o, "pssm alone {}", again.as_ref().err().unwrap_or(&0)).unwrap();
                    assert!(made((again.unwrap(), None)).pssm == r.as_ref().unwrap().pssm);
                    r
                }
                Side::C => {
                    let msa = c_fn!(oracle_blast_psi__PSIMsaNew: unsafe extern "C-unwind" fn(*const PSIMsaDimensions) -> *mut c::Msa)(&dims);
                    for (k, r) in al.iter().enumerate() { for (i, c) in r.iter().enumerate() { *(*(*msa).data.add(k)).add(i) = cell(c) } }
                    let st = c_fn!(oracle_blast_psi__PSICreatePssmWithDiagnostics: c::Create<c::Msa>)(msa, opt, sbp, &req, &mut m, &mut d);
                    let mut again: *mut c::Matrix = null_mut();
                    writeln!(o, "pssm alone {}", c_fn!(oracle_blast_psi__PSICreatePssm: unsafe extern "C-unwind" fn(*const c::Msa, *const PSIBlastOptions, *mut BlastScoreBlk, *mut *mut c::Matrix) -> i32)(msa, opt, sbp, &mut again)).unwrap();
                    let r = if st == 0 { Ok(take(m, d)) } else { Err(st) };
                    assert!(take(again, null_mut()).pssm == r.as_ref().unwrap().pssm);
                    c_fn!(oracle_blast_psi__PSIMsaFree: unsafe extern "C-unwind" fn(*mut c::Msa) -> *mut c::Msa)(msa);
                    r
                }
            }
        };
        writeln!(o, "pssm {}", result.as_ref().err().unwrap_or(&0)).unwrap();
        let y = result.as_mut().unwrap_or_else(|st| panic!("{st} {o}")).diagnostics.take().unwrap();
        let mut x = result.unwrap_or_else(|_| unreachable!());
        let ratios = y.frequency_ratios.as_ref().unwrap();
        if from == From::Ratios {
            let r = match side {
                Side::Rust => psi_create_pssm_from_frequency_ratios(q, &mut *sbp, ratios, (*opt).impala_scaling_factor).map(|m| made((m, None))),
                Side::C => {
                    let mut p: Vec<*const f64> = ratios.rows().iter().map(|r| r.as_ptr()).collect();
                    type F = unsafe extern "C-unwind" fn(*const u8, u32, *mut BlastScoreBlk, *mut *const f64, f64, *mut *mut c::Matrix) -> i32;
                    match c_fn!(oracle_blast_psi__PSICreatePssmFromFrequencyRatios: F)(q.as_ptr(), n as u32, sbp, p.as_mut_ptr(), (*opt).impala_scaling_factor, &mut m) { 0 => Ok(take(m, null_mut())), st => Err(st) }
                }
            };
            writeln!(o, "from ratios {}", r.as_ref().err().unwrap_or(&0)).unwrap();
            x = r.unwrap_or_else(|st| panic!("{st} {o}"));
        }
        for v in &x.pssm { writeln!(o, "{v:?}").unwrap() }
        writeln!(o, "{:?}", x.karlin.map(hex)).unwrap();
        for p in [&y.information_content, &y.gapless_column_weights, &y.sigma, &y.independent_observations] {
            match p { None => o.push_str("-\n"), Some(p) => writeln!(o, "{:?}", p.iter().map(|&v| hex(v)).collect::<Vec<_>>()).unwrap() }
        }
        for p in [&y.interval_sizes, &y.num_matching_seqs] { match p { None => o.push_str("-\n"), Some(p) => writeln!(o, "{p:?}").unwrap() } }
        if let Some(f) = &y.residue_freqs { for v in f.rows() { writeln!(o, "{v:?}").unwrap() } }
        for f in [&y.weighted_residue_freqs, &y.frequency_ratios].into_iter().flatten() { for v in f.rows() { writeln!(o, "{:?}", v.iter().map(|&v| hex(v)).collect::<Vec<_>>()).unwrap() } }
        Profile { ratios: ratios.rows().into_iter().map(|r| r.to_vec()).collect(), pssm: x.pssm, kappa: x.karlin[1], text: o }
    }
}

/// As PsiBlastSetupScoreBlock does; the statistics of the setup are kept.
pub unsafe fn use_profile(side: Side, p: &Profile, sbp: *mut BlastScoreBlk) {
    unsafe {
        if side == Side::C {
            let m = crate::c_fn!(oracle_blast_stat__SPsiBlastScoreMatrixNew: unsafe extern "C-unwind" fn(usize) -> *mut CPsiMatrix)(p.pssm.len());
            for (i, (scores, ratios)) in p.pssm.iter().zip(&p.ratios).enumerate() {
                std::slice::from_raw_parts_mut(*(*(*m).pssm).data.add(i), 28).copy_from_slice(scores);
                std::slice::from_raw_parts_mut(*(*m).freq_ratios.add(i), 28).copy_from_slice(ratios);
            }
            (&raw mut (*sbp).psi_matrix).cast::<*mut CPsiMatrix>().write(m);
        } else {
            let mut m = s_psi_blast_score_matrix_new(p.pssm.len());
            for (to, from) in m.pssm.as_mut().unwrap().data.own_mut().iter_mut().zip(&p.pssm) { to.copy_from_slice(from) }
            for (to, from) in m.freq_ratios.as_mut().unwrap().iter_mut().zip(&p.ratios) { to.copy_from_slice(from) }
            (*sbp).psi_matrix = Some(m);
        }
        for (to, of) in [(karlin(&(*sbp).kbp_psi), karlin(&(*sbp).kbp_std)), (karlin(&(*sbp).kbp_gap_psi), karlin(&(*sbp).kbp_gap_std))] {
            if to.is_null() || (*to).is_null() || (*of).is_null() { continue }          // ungapped searches have no gapped block
            f!(side, blast_stat::blast_karlin_blk_copy, oracle_blast_stat__Blast_KarlinBlkCopy, (_, _))((*to).as_mut(), (*of).as_ref());
        }
    }
}

/// An RPS database in memory, made as makeprofiledb.cpp makes the files.
pub struct Rps { pub info: BlastRPSInfo, pub for_c: CRpsInfo, _karlin: Vec<f64> }
/// `BlastRPSAuxInfo` in C
#[repr(C)]
pub struct CRpsAuxInfo { orig_score_matrix: *const std::ffi::c_char, gap_open_penalty: i32, gap_extend_penalty: i32, ungapped_k: f64, ungapped_h: f64, max_db_seq_length: i32, db_length: i32, scale_factor: f64, karlin_k: *const f64 }
/// `BlastRPSInfo` in C
#[repr(C)]
pub struct CRpsInfo { lookup_header: *const i32, profile_header: *const i32, aux_info: CRpsAuxInfo, freq_header: *const i32, obsr_header: *const i32, freq_ratios_header: *const i32 }
pub unsafe fn rps_database(side: Side, domains: &[Vec<u8>], scale: f64) -> Box<Rps> {
    unsafe {
        let n = domains.len();
        let mut opt = null_mut();
        f!(side, blast_options::psi_blast_options_new, oracle_blast_options__PSIBlastOptionsNew, (_))(own(&mut opt));
        (*opt).impala_scaling_factor = scale;
        let mut lo = null_mut();
        f!(side, blast_options::lookup_table_options_new, oracle_blast_options__LookupTableOptionsNew, (_, _))(eBlastTypeBlastp, own(&mut lo));
        f!(side, blast_options::blast_fill_lookup_table_options, oracle_blast_options__BLAST_FillLookupTableOptions, (_, _, _, _, _))(&mut *lo, eBlastTypePsiBlast, 0, 11. * scale, 3);
        let mut lut: *mut BlastAaLookupTable = null_mut();
        f!(side, blast_aalookup::blast_aa_lookup_table_new, oracle_blast_aalookup__BlastAaLookupTableNew, (_, _))(&*lo, own(&mut lut));
        (*lut).use_pssm = 1;
        let (mut offsets, mut pssm, mut freq, mut karlin) = (vec![0i32], vec![], vec![], vec![]);
        for (k, d) in domains.iter().enumerate() {
            let (blk, info) = setup_queries(side, eBlastTypePsiBlast, std::slice::from_ref(d));
            let mut so = null_mut();
            f!(side, blast_options::blast_scoring_options_new, oracle_blast_options__BlastScoringOptionsNew, (_, _))(eBlastTypePsiBlast, own(&mut so));
            let (mut sbp, mut msg) = (null_mut(), Messages::new(side));
            let st = with_messages!(side, blast_setup::blast_setup_score_blk_init, oracle_blast_setup__BlastSetup_ScoreBlkInit, (A blk.as_ref(), B &mut *info, C &*so, D eBlastTypePsiBlast, E own(&mut sbp), F 1.0; mut msg; G None));
            assert_eq!(st, 0);
            let p = profile(side, d, 77 + k as u64, 12, From::Msa, sbp, opt);
            karlin.push(p.kappa);
            let mut rows: Vec<Vec<i32>> = p.pssm.clone();
            rows.push(vec![-BLAST_SCORE_MAX; 28]);
            let mut loc = null_mut();
            add_range(side, &mut loc, 0, d.len() as i32 - 1);
            if side == Side::C {
                let mut ptrs: Vec<*mut i32> = rows.iter_mut().map(|r| r.as_mut_ptr()).collect();
                crate::c_fn!(oracle_blast_aalookup__BlastAaLookupIndexQuery: unsafe extern "C-unwind" fn(*mut BlastAaLookupTable, *mut *mut i32, *mut c_void, *mut BlastSeqLoc, i32))(lut, ptrs.as_mut_ptr(), null_mut(), loc, *offsets.last().unwrap());
            } else {
                let rows: Vec<ScoreRow> = rows.iter().map(|r| r[..].try_into().unwrap()).collect();
                blast_aa_lookup_index_query(&mut *lut, &rows, None, loc.as_ref(), *offsets.last().unwrap());
            }
            give_back(side, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, own(&mut loc).take());
            pssm.extend(rows.concat());
            for r in &p.ratios { freq.extend(r.iter().map(|&v| (v * 1e9).round() as i32)) }
            freq.extend([0; 28]);
            offsets.push(offsets.last().unwrap() + d.len() as i32 + 1);
            free_score_blk(side, sbp);
            give_back(side, blast_oracle::generated::oracle_blast_options__BlastScoringOptionsFree as _, own(&mut so).take());
            free_blk(side, blk);
            free_info(side, info);
        }
        f!(side, blast_aalookup::blast_aa_lookup_finalize, oracle_blast_aalookup__BlastAaLookupFinalize, (_, _))(&mut *lut, eBackbone);
        // The legacy layout: hits point at the end of the word, holes in the overflow array closed.
        let blast_rs::algo::blast::core::blast_aalookup::AaLookupBones::Backbone(Some(cells), over) = (*lut).bones_enum() else { panic!("another kind of cells") };
        // those of the original have no length
        let cells = std::slice::from_raw_parts(cells.raw() as *const [i32; 4], (*lut).backbone_size as usize);
        let over = blast_rs::algo::blast::core::c_array::array_ptr(over) as *const i32;
        let (mut backbone, mut overflow) = (vec![], vec![]);
        for c in cells {
            let mut c = *c;
            if c[0] > 3 {
                let at = c[1] as usize;
                c[1] = *over.add(at) + 2;
                c[2] = overflow.len() as i32 * 4;
                for i in 1..c[0] as usize { overflow.push(*over.add(at + i) + 2) }
            } else { for i in 0..c[0] as usize { c[1 + i] += 2 } }
            backbone.extend(c);
        }
        backbone.resize((32768 + 1) * 4, 0);
        let h = size_of::<BlastRPSLookupFileHeader>() / 4;
        let mut lookup = vec![0i32; h];
        lookup[0] = RPS_MAGIC_NUM_28;
        lookup[h - 2] = 4 * h as i32;
        lookup[h - 1] = 4 * (h + backbone.len() + overflow.len()) as i32;
        lookup.extend(backbone);
        lookup.extend(overflow);
        let head = [vec![RPS_MAGIC_NUM_28, n as i32], offsets].concat();
        give_back(side, blast_oracle::generated::oracle_blast_aalookup__BlastAaLookupTableDestruct as _, own(&mut lut).take());
        give_back(side, blast_oracle::generated::oracle_blast_options__LookupTableOptionsFree as _, own(&mut lo).take());
        give_back(side, blast_oracle::generated::oracle_blast_options__PSIBlastOptionsFree as _, own(&mut opt).take());
        let file = |numbers: Vec<i32>| Shared::from(CArray::from(&numbers[..]));
        let (lookup, pssm, freq) = (file(lookup), file([head.clone(), pssm].concat()), file([head, freq].concat()));
        let (gap_open_penalty, gap_extend_penalty, scale_factor) = (11, 1, scale);
        let for_c = CRpsInfo {
            lookup_header: lookup.as_ptr(), profile_header: pssm.as_ptr(), freq_header: std::ptr::null(), obsr_header: std::ptr::null(), freq_ratios_header: freq.as_ptr(),
            aux_info: CRpsAuxInfo { orig_score_matrix: c"BLOSUM62".as_ptr(), gap_open_penalty, gap_extend_penalty, ungapped_k: 0., ungapped_h: 0., max_db_seq_length: 0, db_length: 0, scale_factor, karlin_k: karlin.as_ptr() },
        };
        let info = BlastRPSInfo {
            lookup_header: lookup, profile_header: BlastRPSProfileHeader::new(pssm), freq_ratios_header: BlastRPSProfileHeader::new(freq),
            aux_info: BlastRPSAuxInfo { orig_score_matrix: c"BLOSUM62".into(), gap_open_penalty, gap_extend_penalty, scale_factor, karlin_k: karlin.clone(), ..Default::default() },
            ..Default::default()
        };
        Box::new(Rps { info, for_c, _karlin: karlin })
    }
}

pub unsafe fn show_mapping(o: &mut String, r: &super::hits::Mapping) {
    unsafe {
        for (q, list) in r.lists().iter().enumerate() {
            writeln!(o, "read {q}").unwrap();
            for x in list {
                writeln!(o, " chain ctx {} oid {} score {} count {} conf {} adapter {} polyA {} pair {}", x.context, x.oid, x.score, x.count, x.pair_conf, x.adapter, x.poly_a, x.pair.unwrap_or(-1)).unwrap();
                for &h in &x.hits {
                    show_hsp(o, (&raw const *h).cast_mut());
                    let i = &h.map_info;
                    if let Some(i) = i {
                        write!(o, "    edges {} {} flags {}", i.left_edge, i.right_edge, i.flags).unwrap();
                        if let Some(b) = &i.edits { for k in 0..b.num_edits as usize { let e = &*(&raw const b.edits).cast::<*const blast_rs::algo::blast::core::jumper::JumperEdit>().read().add(k); write!(o, " {}:{}>{}", e.query_pos, e.query_base, e.subject_base).unwrap() } }
                        if let Some(v) = &i.subject_overhangs {
                            for (p, n) in [(&v.left, v.left_len), (&v.right, v.right_len)] { let p = (&raw const *p).cast::<*const u8>().read(); write!(o, " {:?}", if p.is_null() { &[][..] } else { std::slice::from_raw_parts(p, n as usize) }).unwrap() }
                        }
                        o.push('\n');
                    }
                }
            }
        }
    }
}
