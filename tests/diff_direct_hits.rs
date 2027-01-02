//! Direct comparisons of functions on alignments that no search reaches: lists and streams of
//! hits, query chunks, chains of mapped reads, ungapped jumper extensions, word counting.
#![allow(non_upper_case_globals)]
#[macro_use]
mod common;
use blast_rs::algo::blast::core::{blast_def::*, c_array::CArray, blast_hits::*, blast_itree::*, blast_nalookup::*, blast_options::*, blast_program::*, blast_query_info::*, gapinfo::*, blast_hspstream::*, split_query::*, hspfilter_besthit::*, hspfilter_culling::{LinkedHSP, s_add_hs_pto_list}, hspfilter_mapper::*, jumper::*, spliced_hits::*};
use common::blocks::*;
use std::ptr::null;
use common::messages::Messages;
use common::{Rng, gaps, hits::*, search::*};
use std::ffi::c_void;
use std::mem::ManuallyDrop;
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
type PackedRight = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut u32, *mut i32, *mut i32, *mut gaps::JumperBlock, *mut i32, u8, *mut i32, *mut JUMP) -> i32;
type PackedLeft = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut u32, *mut i32, *mut i32, *mut gaps::JumperBlock, *mut i32, *mut JUMP) -> i32;
type FastRight = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut u32, *mut i32, *mut i32, *mut i32, *mut i32) -> i32;
type FastLeft = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut u32, *mut i32, *mut i32, *mut i32) -> i32;
type ExtendRight = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut i32, *mut i32, *mut gaps::Block, u8) -> i32;
type ExtendLeft = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut i32, *mut i32, *mut gaps::Block) -> i32;
macro_rules! say { ($o:expr, $($t:tt)*) => { writeln!($o, $($t)*).unwrap() } }

/// An alignment without gaps.
unsafe fn hit(s: Side, context: i32, score: i32, q: i32, t: i32, len: i32, evalue: f64) -> *mut BlastHSP {
    unsafe {
        let h = Box::into_raw(k!(s, blast_hsp_new()));
        (*h).context = context; (*h).score = score; (*h).evalue = evalue; (*h).num = 1;
        (*h).query = BlastSeg { frame: 0, offset: q, end: q + len, gapped_start: q + len / 2 };
        (*h).subject = BlastSeg { frame: 0, offset: t, end: t + len, gapped_start: t + len / 2 };
        h
    }
}
unsafe fn list(s: Side, oid: i32, query: i32, hits: &[*mut BlastHSP]) -> *mut BlastHSPList {
    unsafe {
        let l = Box::into_raw(k!(s, blast_hsp_list_new(0)));
        (*l).oid = oid; (*l).query_index = query;
        for &h in hits { k!(s, blast_hsp_list_save_hsp(&mut *l, Box::from_raw(h))); }
        (*l).best_evalue = hits.iter().map(|&h| (*h).evalue).fold(f64::INFINITY, f64::min);
        l
    }
}
unsafe fn show_list(o: &mut String, l: *mut BlastHSPList) {
    unsafe {
        if l.is_null() { say!(o, "no list"); return }
        say!(o, "oid {} query {} n {} best {}", (*l).oid, (*l).query_index, (*l).hspcnt, hex((*l).best_evalue));
        for i in 0..(*l).hspcnt as usize { show_hsp(o, *(*l).hsps_ptr().add(i)) }
    }
}
/// Hits of `queries` queries (`contexts` each) to many sequences, ties included.
unsafe fn results(s: Side, seed: u64, queries: i32, contexts: i32, subjects: i32, size: i32) -> *mut BlastHSPResults {
    let mut g = Rng(seed);
    unsafe {
        let r = Box::into_raw(k!(s, blast_hsp_results_new(queries)));
        for q in 0..queries { for oid in 0..subjects {
            let v = some_hits(s, &mut g, q, contexts);
            if v.is_empty() { continue }
            k!(s, blast_hsp_results_insert_hsp_list(&mut *r, Some(Box::from_raw(list(s, oid, q, &v))), size));
        } }
        r
    }
}
unsafe fn some_hits(s: Side, g: &mut Rng, q: i32, contexts: i32) -> Vec<*mut BlastHSP> {
    (0..g.range(0, 7)).map(|_| { let score = g.range(30, 60); let (c, a, b, n) = (g.range(0, contexts - 1), g.range(0, 200), g.range(0, 300), g.range(10, 90)); unsafe { hit(s, q * contexts + c, score, a, b, n, 10f64.powi(5 - score / 3)) } }).collect()
}
struct Setup { x: Opts, info: *mut BlastQueryInfo, blk: *mut BLAST_SequenceBlk }
unsafe fn setup(s: Side, p: EBlastProgramType, queries: usize, len: usize) -> Setup {
    unsafe {
        let mut g = Rng(77);
        let q: Vec<Vec<u8>> = (0..queries).map(|_| random(&mut g, len, p & 1 != 0)).collect();
        let (blk, info) = setup_queries(s, p, &q);
        let mut x = Opts { lut: null_mut(), qsup: null_mut(), word: null_mut(), ext: null_mut(), hit: null_mut(), score: null_mut(), eff: null_mut(), psi: null_mut(), db: null_mut(), side: s, program: p };
        k!(s, blast_init_default_options(p, own(&mut x.lut), own(&mut x.qsup), own(&mut x.word), own(&mut x.ext), own(&mut x.hit), own(&mut x.score), own(&mut x.eff), own(&mut x.psi), own(&mut x.db)));
        Setup { x, info, blk }
    }
}
unsafe fn stream(s: Side, t: &Setup, queries: i32) -> Stream {
    unsafe {
        let w = common::search::collector(s, t.x.hit, 0, 1, t.info, t.blk);
        Stream::new(s, t.x.program, &*t.x.ext, queries, w)
    }
}

#[test]
fn single_alignments() {
    both("offsets, lengths, copies", |s, o| unsafe {
        let mut g = Rng(1);
        for n in 0..400 {
            let h = hit(s, 0, g.range(20, 90), g.range(0, 60), g.range(0, 60), g.range(5, 60), 0.1);
            (*h).query.frame = g.range(-3, 3) as i16;
            (*h).subject.frame = if n % 4 == 0 { (*h).query.frame } else { g.range(-3, 3) as i16 };
            say!(o, "{} {}", k!(s, s_hsp_start_diag(&*h)), k!(s, s_hsp_end_diag(&*h)));
            for _ in 0..2 {
                let (mut l, mut a, mut b) = (0, 0, 0);
                k!(s, blast_hsp_calc_length_and_gaps(&*h, &mut l, &mut a, &mut b));
                say!(o, "{l} {a} {b}");
                for p in [eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx] {
                    let mut v = [0; 4];
                    let v2 = v.as_mut_ptr();
                    k!(s, blast_hsp_get_adjusted_offsets(p, &*h, 400, 500, &mut *v2, &mut *v2.add(1), &mut *v2.add(2), &mut *v2.add(3)));
                    say!(o, "{v:?}");
                }
                if (*h).gap_info.is_none() {
                    let mut e = k!(s, gap_edit_script_new(5));
                    let (op_type, num) = common::gaps::script_arrays(e.as_mut().unwrap());
                    for i in 0..5 { op_type[i] = [eGapAlignSub, eGapAlignIns, eGapAlignSub, eGapAlignDel, eGapAlignSub][i]; num[i] = g.range(1, 9) }
                    (*h).gap_info = e;
                }
            }
            if n % 2 == 0 { (*h).pat_info = Some(Box::new(SPHIHspInfo { index: n, length: 0 })) }
            let c = Box::into_raw(k!(s, s_blast_hsp_copy(&*h)));
            show_hsp(o, c);
            say!(o, "{}", (&*c).pat_info.as_ref().map_or(-1, |p| p.index));
            free_hsp(s, c); free_hsp(s, h);
        }
    });
    both("comparators and merging", |s, o| unsafe {
        let mut g = Rng(2);
        for _ in 0..3000 {
            let mk = |g: &mut Rng| { let h = hit(s, 0, g.range(20, 24), g.range(0, 20), g.range(0, 20), g.range(5, 25), 0.1); (*h).subject.frame = (g.below(5) == 0) as i16; h };
            let (a, b) = (mk(&mut g), mk(&mut g));
            // (the hits are freed below)
            let [mut x, mut y] = [a, b].map(|h| std::mem::ManuallyDrop::new(BlastHSPwOid { hsp: Some(Box::from_raw(h)), oid: g.range(0, 2) }));
            let (p, q) = ((&raw mut x).cast::<c_void>(), (&raw mut y).cast::<c_void>());
            say!(o, "{} {}", k!(s, s_compare_oid_hs_pw_oid(p, q)), k!(s, s_compare_score_hs_pw_oid(p, q)));
            let (mut l, mut m): (BlastHSPList, BlastHSPList) = (std::mem::zeroed(), std::mem::zeroed());
            (l.hspcnt, m.hspcnt) = (g.range(1, 3), g.range(1, 3));
            let (lp, mp) = (&raw mut l, &raw mut m);
            say!(o, "{}", k!(s, s_compare_hsplist_hspcnt((&raw const lp).cast(), (&raw const mp).cast())));
            say!(o, "{}", k!(s, s_blast_merge_two_hs_ps(&mut *a, &mut *b, (g.below(2)) as u8)));
            show_hsp(o, a);
            free_hsp(s, a); free_hsp(s, b);
        }
    });
    both("partial translation", |s, o| unsafe {
        let mut g = Rng(3);
        let code: &'static [u8; 64] = Box::leak(Box::new(std::array::from_fn(|i| 1 + (i * 7 % 24) as u8)));
        let raw: Vec<u8> = (0..9000).map(|_| 1 << g.below(4)).collect();
        for n in 0..120 {
            let len = g.range(600, 8998);
            let mut b = Lent::new(&raw[1..], len);
            let oof = n % 3 == 0;
            let unit = if oof { 1 } else { 3 };
            let at = g.range(0, len / unit - 60);
            let h = hit(s, 0, 50, 0, at, 50, 0.);
            (*h).subject.frame = [1, 2, 3, -1, -2, -3][n % 6];
            let (mut buf, mut sub, mut l, mut sh) = (None, null(), 0, 0);
            say!(o, "{}", swapped!(s, blast_hits::blast_hsp_get_partial_subject_translation, oracle_blast_hits__Blast_HSPGetPartialSubjectTranslation, (A b.get(s), B &mut *h, C oof as u8; &'static [u8; 64], code; *const u8, code.as_ptr(); D &mut buf, E &mut sub, F &mut l, G &mut sh)));
            say!(o, "{l} {sh} {} {:?}", sub.offset_from(buf.as_ref().unwrap().raw()), std::slice::from_raw_parts(sub, l as usize - if oof { 2 } else { 0 }));
            show_hsp(o, h);
            if s == Side::C { let buf = std::mem::ManuallyDrop::new(buf); libc::free(buf.as_ref().unwrap().raw().cast()) }
            free_hsp(s, h);
        }
    });
}
#[test]
fn lists_of_hits() {
    both("heap and score cutoff", |s, o| unsafe {
        let mut g = Rng(5);
        let t = setup(s, eBlastTypeBlastp, 1, 100);
        for size in [1, 2, 5, 30] {
            // A list that is a heap with the worst hit on top.
            let mut v: Vec<*mut BlastHSP> = (0..size).map(|_| hit(s, 0, g.range(30, 60), g.range(0, 90), g.range(0, 90), 20, 0.1)).collect();
            v.sort_by_key(|&h| ((*h).score, -(*h).subject.offset, -(*h).query.offset));
            let l = list(s, 3, 0, &v);
            for _ in 0..60 { 
                let mut h = hit(s, 0, g.range(30, 70), g.range(0, 90), g.range(0, 90), 20, 0.1);
                if s == Side::C { crate::c_fn!(oracle_blast_hits__s_BlastHSPListInsertHSPInHeap: unsafe extern "C-unwind" fn(*mut BlastHSPList, *mut *mut BlastHSP))(l, &mut h) } else { s_blast_hsp_list_insert_hsp_in_heap(&mut *l, Box::from_raw(h)) }
                show_list(o, l)
            }
            for c in [0, 62, 65, 99] { (*t.x.hit).cutoff_score = c; say!(o, "{}", k!(s, blast_hsp_list_reap_by_raw_score(l.as_mut(), &*t.x.hit))); show_list(o, l) }
            free_list(s, l);
        }
        say!(o, "{}", k!(s, blast_hsp_list_reap_by_raw_score(None, &*t.x.hit)));
        let mut b = None;
        for gapped in [0, 1] { for comp in [0, 2] {
            (*t.x.score).gapped_calculation = gapped; (*t.x.ext).composition_based_stats = comp;
            say!(o, "{}", k!(s, s_blast_hits_parameters_new(t.x.hit.as_ref(), t.x.ext.as_ref(), t.x.score.as_ref(), &mut b)));
            say!(o, "{:?}", b.as_ref().map(|b| (b.prelim_hitlist_size, b.hsp_num_max)));
            give_back(s, blast_oracle::generated::oracle_blast_hits__SBlastHitsParametersFree as _, b.take());
        } }
    });
    both("limits on the number of hits", |s, o| unsafe {
        for limit in [0, 1, 7, 20, 60, 100, 100000] {
            let r = results(s, 8, 3, 1, 25, 100);
            say!(o, "{}", k!(s, s_trim_results_by_total_hsp_limit(&mut *r, limit)));
            show_results(o, r);
            free_results(s, r);
            let r = results(s, 8, 3, 1, 25, 100);
            let mut over = [0u8; 3];
            say!(o, "{}", swapped!(s, blast_hits::s_trim_results_by_total_hsp_limit_ex, oracle_blast_hits__s_TrimResultsByTotalHSPLimitEx, (A &mut *r, B if limit == 0 { 5 } else { limit }; Option<&mut [u8]>, Some(&mut over); *mut u8, over.as_mut_ptr(); )));
            say!(o, "{over:?}");
            show_results(o, r);
            free_results(s, r);
        }
    });
    both("query coverage by better hits", |s, o| unsafe {
        for p in [eBlastTypeBlastp, eBlastTypeBlastn] { for level in [10, 50, 80, 101] {
            let n = if p == eBlastTypeBlastn { 2 } else { 1 };
            let t = setup(s, p, 3, 300);
            for i in 0..3 * n { (*t.info).contexts_mut()[i as usize].frame = if n == 2 && i % 2 == 1 { -1 } else { n as i8 - 1 } as _ }
            let r = results(s, 9, 3, n, 25, 100);
            say!(o, "{}", k!(s, blast_hsp_results_apply_masklevel(&mut *r, &*t.info, level, 2000)));
            show_results(o, r);
            free_results(s, r);
        } }
    });
    both("redundant hits", |s, o| unsafe {
        let mut g = Rng(10);
        let t = setup(s, eBlastTypeBlastp, 3, 300);
        type Add = unsafe extern "C-unwind" fn(*mut BlastHSP, *mut c_void, &BlastQueryInfo, EITreeIndexMethod) -> i16;
        type Count = unsafe extern "C-unwind" fn(*mut c_void, *mut BlastHSP, &BlastQueryInfo) -> i32;
        let mut tree = (s == Side::Rust).then(|| blast_interval_tree_init(0, 903, 0, 700));
        let c_tree = if s == Side::C { c_fn!(oracle_blast_itree__Blast_IntervalTreeInit: unsafe extern "C-unwind" fn(i32, i32, i32, i32) -> *mut c_void)(0, 903, 0, 700) } else { null_mut() };
        let mut kept = vec![];
        for _ in 0..400 {
            let h = hit(s, g.range(0, 2), g.range(20, 90), g.range(0, 200), g.range(0, 300), g.range(5, 95), 0.);
            if s == Side::C {
                say!(o, "{}", c_fn!(oracle_blast_itree__BlastIntervalTreeNumRedundant: Count)(c_tree, h, &*t.info));
                say!(o, "{}", c_fn!(oracle_blast_itree__BlastIntervalTreeAddHSP: Add)(h, c_tree, &*t.info, eQueryOnly));
            } else {
                let tree = tree.as_mut().unwrap();
                say!(o, "{}", blast_interval_tree_num_redundant(tree, &*h, &*t.info));
                say!(o, "{}", blast_interval_tree_add_hsp(&*h, tree, &*t.info, eQueryOnly));
            }
            kept.push(h);
        }
        if s == Side::C { c_fn!(oracle_blast_itree__Blast_IntervalTreeFree: unsafe extern "C-unwind" fn(*mut c_void) -> *mut c_void)(c_tree); }
        for h in kept { free_hsp(s, h); }
    });
    both("patterns apart", |s, o| unsafe {
        let r = results(s, 12, 1, 1, 30, 100);
        let l = &**(*r).hit_lists_ptr();
        let mut n = 0;
        for i in 0..l.hsplist_count as usize { let h = &**l.lists_ptr().add(i); for j in 0..h.hspcnt as usize { (**h.hsps_ptr().add(j)).pat_info = Some(Box::new(SPHIHspInfo { index: n % 4, length: 0 })); n += 3 } }
        let mut q: SPHIQueryInfo = *blast_rs::algo::blast::core::pattern::sphi_query_info_new();
        say!(o, "{} {}", k!(s, phi_blast_hsp_results_split(Some(&*r), None)).is_none(), k!(s, phi_blast_hsp_results_split(Some(&*r), Some(&q))).is_none());
        q.num_patterns = 5;
        let v: *mut *mut BlastHSPResults = k!(s, phi_blast_hsp_results_split(Some(&*r), Some(&q))).unwrap().into_raw().cast();
        for i in 0..5 { let p = *v.add(i); if p.is_null() { say!(o, "{i} none") } else { show_results(o, p); free_results(s, p); } }
        if s == Side::C { libc::free(v.cast()) } else { drop(CArray::<*mut BlastHSPResults>::from_raw(v)) }
        let v: *mut *mut BlastHSPResults = k!(s, phi_blast_hsp_results_split(None, Some(&q))).unwrap().into_raw().cast();
        say!(o, "{}", (0..5).all(|i| (*v.add(i)).is_null()));
        if s == Side::C { libc::free(v.cast()) } else { drop(CArray::<*mut BlastHSPResults>::from_raw(v)) }
        free_results(s, r);
    });
    both("hit lists merged", |s, o| unsafe {
        for (split, gap) in [([-1, -1], 1), ([120, -1], 1), ([120, 90], 0), ([60, 60], 1)] {
            let (a, b) = (results(s, 20, 1, 2, 40, 100), results(s, 21, 1, 2, 30, 100));
            let merge = |a: *mut BlastHSPResults, b: *mut BlastHSPResults| {
                let (a, b) = (&mut *(*a).hit_lists_ptr(), &mut *(*b).hit_lists_ptr());
                swapped!(s, blast_hits::blast_hit_list_merge, oracle_blast_hits__Blast_HitListMerge, (A own(a), B own(b), C 2; &[i32], &split; *const i32, split.as_ptr(); D 40, E gap))
            };
            say!(o, "{}", merge(a, b));
            say!(o, "{}", (*(*a).hit_lists_ptr()).is_null());
            show_results(o, b);
            say!(o, "{}", merge(a, b));
            say!(o, "{}", merge(b, a));
            show_results(o, a);
            free_results(s, a); free_results(s, b);
        }
    });
}
#[test]
fn streams() {
    both("results from streams", |s, o| unsafe {
        let mut b = None;
        for limit in [0, 1, 40, 100000] { for ex in [false, true] {
            let t = setup(s, eBlastTypeBlastp, 3, 300);
            say!(o, "{}", k!(s, s_blast_hits_parameters_new(t.x.hit.as_ref(), t.x.ext.as_ref(), t.x.score.as_ref(), &mut b)));
            let st = stream(s, &t, 3);
            let mut g = Rng(30);
            for oid in 0..40 { for q in 0..3 { let v = some_hits(s, &mut g, q, 1); if v.is_empty() { continue } say!(o, "{}", st.write(list(s, oid, q, &v))) } }
            let mut over = [9u8; 3];
            let r = st.to_results(3, b.take().unwrap(), limit, &mut over, ex);
            say!(o, "{over:?}");
            show_results(o, r);
            free_results(s, r);
        } }
    });
    both("closing", |s, o| unsafe {
        for (worst, step) in [(-10, 0.01), (-60, 0.05), (-170, 0.1), (3, 0.004)] {
            let mut t = setup(s, eBlastTypeBlastp, 2, 300);
            t.x.hits(1e9, 5000, 0, 0);
            let st = stream(s, &t, 2);
            for oid in 0..2400 { for q in 0..=(oid % 5 == 0) as i32 {
                let e = if worst == 3 && oid < 700 { 0. } else { 10f64.powf(worst as f64 + step * oid as f64) };
                st.write(list(s, oid, q, &[hit(s, q, 90 - oid / 100, 5, 5, 30, e)]));
            } }
            if step == 0.004 { st.simple_close() }
            st.cbs_close(500);
            for i in 0..2 { let h = &**(*st.results()).hit_lists_ptr().add(i); say!(o, "{}", h.hsplist_count) }
            loop { let mut l = null_mut(); let r = st.read(&mut l); if r != 0 && l.is_null() { say!(o, "end {r}"); break } say!(o, "{r} {} {}", (*l).oid, (*l).query_index); free_list(s, l); if r == 0 { say!(o, "eof"); break } }
        }
    });
}
/// The block of a split query, on either side
enum Chunks { C(*mut c_void), R(SSplitQueryBlk) }
type AllOfChunk = ((usize, usize), usize, Vec<u32>, Vec<i32>, Vec<u32>);
impl Chunks {
    fn new(s: Side) -> Self {
        if s == Side::C { Chunks::C(unsafe { c_fn!(oracle_split_query__SplitQueryBlkNew: unsafe extern "C-unwind" fn(u32, u8) -> *mut c_void)(2, 1) }) } else { Chunks::R(split_query_blk_new(2, 1).unwrap()) }
    }
    fn overlap(&mut self, size: usize) -> (usize, u8) {
        match self {
            Chunks::C(b) => unsafe {
                c_fn!(oracle_split_query__SplitQueryBlk_SetChunkOverlapSize: unsafe extern "C-unwind" fn(*mut c_void, usize) -> i16)(*b, size);
                (c_fn!(oracle_split_query__SplitQueryBlk_GetChunkOverlapSize: unsafe extern "C-unwind" fn(*mut c_void) -> usize)(*b), c_fn!(oracle_split_query__SplitQueryBlk_AllowGap: unsafe extern "C-unwind" fn(*mut c_void) -> u8)(*b))
            },
            Chunks::R(b) => { split_query_blk_set_chunk_overlap_size(b, size); (split_query_blk_get_chunk_overlap_size(b), split_query_blk_allow_gap(b)) }
        }
    }
    fn add_query(&mut self, q: u32, chunk: u32) -> i16 {
        match self { Chunks::C(b) => unsafe { c_fn!(oracle_split_query__SplitQueryBlk_AddQueryToChunk: unsafe extern "C-unwind" fn(*mut c_void, u32, u32) -> i16)(*b, q, chunk) }, Chunks::R(b) => split_query_blk_add_query_to_chunk(b, q, chunk) }
    }
    fn add_context(&mut self, c: i32, chunk: u32) -> i16 {
        match self { Chunks::C(b) => unsafe { c_fn!(oracle_split_query__SplitQueryBlk_AddContextToChunk: unsafe extern "C-unwind" fn(*mut c_void, i32, u32) -> i16)(*b, c, chunk) }, Chunks::R(b) => split_query_blk_add_context_to_chunk(b, c, chunk) }
    }
    fn add_offset(&mut self, c: u32, chunk: u32) -> i16 {
        match self { Chunks::C(b) => unsafe { c_fn!(oracle_split_query__SplitQueryBlk_AddContextOffsetToChunk: unsafe extern "C-unwind" fn(*mut c_void, u32, u32) -> i16)(*b, c, chunk) }, Chunks::R(b) => split_query_blk_add_context_offset_to_chunk(b, c, chunk) }
    }
    fn bounds(&mut self, chunk: u32, from: u32, to: u32) -> i16 {
        match self { Chunks::C(b) => unsafe { c_fn!(oracle_split_query__SplitQueryBlk_SetChunkBounds: unsafe extern "C-unwind" fn(*mut c_void, u32, u32, u32) -> i16)(*b, chunk, from, to) }, Chunks::R(b) => split_query_blk_set_chunk_bounds(b, chunk, from, to) }
    }
    /// Bounds, number of queries, queries, contexts and offsets of a chunk
    fn all(&self, chunk: u32) -> Option<AllOfChunk> {
        match self {
            Chunks::C(b) => unsafe {
                type G<T> = unsafe extern "C-unwind" fn(*mut c_void, u32, *mut T) -> i16;
                let (mut x, mut y, mut m, mut q, mut v, mut w, mut k) = (0, 0, 0, null_mut(), null_mut(), null_mut(), 0u32);
                let r = c_fn!(oracle_split_query__SplitQueryBlk_GetChunkBounds: unsafe extern "C-unwind" fn(*mut c_void, u32, *mut usize, *mut usize) -> i16)(*b, chunk, &mut x, &mut y);
                assert_eq!(r, c_fn!(oracle_split_query__SplitQueryBlk_GetNumQueriesForChunk: G<usize>)(*b, chunk, &mut m));
                assert_eq!(r, c_fn!(oracle_split_query__SplitQueryBlk_GetQueryIndicesForChunk: G<*mut u32>)(*b, chunk, &mut q));
                assert_eq!(r, c_fn!(oracle_split_query__SplitQueryBlk_GetQueryContextsForChunk: unsafe extern "C-unwind" fn(*mut c_void, u32, *mut *mut i32, *mut u32) -> i16)(*b, chunk, &mut v, &mut k));
                assert_eq!(r, c_fn!(oracle_split_query__SplitQueryBlk_GetContextOffsetsForChunk: G<*mut u32>)(*b, chunk, &mut w));
                if r != 0 { return None }
                let ends = |p: *mut u32| (0..).map(|i| *p.add(i)).take_while(|x| *x != u32::MAX).collect();
                let all = ((x, y), m, ends(q), std::slice::from_raw_parts(v, k as usize).to_vec(), ends(w));
                for p in [q.cast::<c_void>(), v.cast(), w.cast()] { libc::free(p) }
                Some(all)
            },
            Chunks::R(b) => {
                let bounds = split_query_blk_get_chunk_bounds(b, chunk);
                let n = split_query_blk_get_num_queries_for_chunk(b, chunk);
                let q = split_query_blk_get_query_indices_for_chunk(b, chunk);
                let v = split_query_blk_get_query_contexts_for_chunk(b, chunk);
                let w = split_query_blk_get_context_offsets_for_chunk(b, chunk);
                Some((bounds?, n?, q?.to_vec(), v?.to_vec(), w?.to_vec()))
            }
        }
    }
    unsafe fn merge(&self, chunk: u32, from: &Stream, to: &Stream) -> i32 {
        unsafe { match self { Chunks::C(b) => c_fn!(oracle_blast_hspstream__BlastHSPStreamMerge: unsafe extern "C-unwind" fn(*mut c_void, u32, *mut CStream, *mut CStream) -> i32)(*b, chunk, from.c(), to.c()), Chunks::R(b) => blast_hsp_stream_merge(b, chunk, &mut from.rust().lock().unwrap(), &mut to.rust().lock().unwrap()) } }
    }
}
impl Drop for Chunks { fn drop(&mut self) { if let Chunks::C(b) = self { unsafe { c_fn!(oracle_split_query__SplitQueryBlkFree: unsafe extern "C-unwind" fn(*mut c_void) -> *mut c_void)(*b); } } } }

#[test]
fn query_chunks() {
    both("bookkeeping and merging", |s, o| unsafe {
        for (p, n) in [(eBlastTypeBlastp, 1u32), (eBlastTypeBlastx, 6)] {
            // Three queries, the second one running on into the second chunk.
            let mut b = Chunks::new(s);
            say!(o, "{:?}", b.overlap(60));
            for (chunk, q, from) in [(0, 0, 0), (0, 1, 0), (1, 1, 140), (1, 2, 0), (2, 2, 0)] {
                say!(o, "{}", b.add_query(q, chunk));
                for c in 0..n { say!(o, "{} {}", b.add_context((q * n + c) as i32, chunk), b.add_offset(if c < 3 { from } else { 0 }, chunk)) }
            }
            for (c, lo, hi) in [(0, 0, 500), (1, 440, 900), (2, 1, 2)] { say!(o, "{}", b.bounds(c, lo, hi)) }
            for c in 0..3 { say!(o, "{:?}", b.all(c)) }
            let mut all = setup(s, p, 3, 900);
            all.x.hits(1e9, 100, 0, 0);
            let whole = stream(s, &all, 3);
            for c in 0..2 {
                let mut t = setup(s, p, 2, 900);
                t.x.hits(1e9, 100, 0, 0);
                let part = stream(s, &t, 2);
                let mut g = Rng(40);
                for oid in 0..30 { for q in 0..2 { let v = some_hits(s, &mut g, q, n as i32); if v.is_empty() { continue } part.write(list(s, oid, q, &v)); } }
                say!(o, "{}", b.merge(c, &part, &whole));
                show_results(o, whole.results());
            }
        }
    });
}
/// The pointer that it is in memory: an array of the C side has no length in front
fn raw<T>(array: &Option<CArray<T>>) -> *mut T {
    unsafe { (&raw const *array).cast::<*mut T>().read() }
}
/// A mapped stretch without gaps; the letters at `bad` differ.
unsafe fn mapped(s: Side, query: &[u8], q: i32, t: i32, len: i32, bad: &[i32]) -> *mut BlastHSP {
    unsafe {
        let h = hit(s, 0, len - 5 * bad.len() as i32, q, t, len, 0.);
        (*h).query.frame = 1;
        let mut e = k!(s, gap_edit_script_new(1));
        let (op_type, num) = common::gaps::script_arrays(e.as_mut().unwrap());
        (op_type[0], num[0]) = (eGapAlignSub, len);
        (*h).gap_info = e;
        let mut m = k!(s, blast_hsp_mapping_info_new());
        let mut d = k!(s, jumper_edits_block_new(bad.len() as i32 + 1)).unwrap();
        let edits = raw(&d.edits);
        for (i, &b) in bad.iter().enumerate() { let c = query[(q + b) as usize]; *edits.add(i) = JumperEdit { query_pos: q + b, query_base: c, subject_base: c ^ 1 } }
        d.num_edits = bad.len() as i32;
        m.edits = Some(d);
        (m.left_edge, m.right_edge) = (0xb3, 0xc7);
        let bases: Vec<u8> = (0..40).map(|i| (i % 9 * 7 + 1) % 4).collect();
        let side_bases = || match s {
            Side::Rust => Some(CArray::from(&bases[..])),
            Side::C => {
                let p: *mut u8 = libc::malloc(40).cast();
                p.copy_from_nonoverlapping(bases.as_ptr(), 40);
                std::mem::transmute::<*mut u8, Option<CArray<u8>>>(p)
            }
        };
        m.subject_overhangs = Some(Box::new(SequenceOverhangs { left_len: 40, right_len: 40, left: side_bases(), right: side_bases() }));
        (*h).map_info = Some(m);
        h
    }
}
/// A list of chains
enum Chains { C(*mut CChain), Rust(HSPChains, Option<ChainId>) }
type FreeChain = unsafe extern "C-unwind" fn(*mut CChain) -> *mut CChain;
unsafe fn container(h: *mut BlastHSP) -> Box<HSPContainer> { unsafe { hsp_container_new(&mut Some(Box::from_raw(h))) } }
unsafe fn c_chain(context: i32, oid: i32, hits: &[*mut BlastHSP]) -> *mut CChain {
    unsafe {
        let c = c_fn!(oracle_spliced_hits__HSPChainNew: unsafe extern "C-unwind" fn(i32) -> *mut CChain)(context);
        (*c).oid = oid;
        (*c).score = hits.iter().map(|&h| (*h).score).sum();
        let mut at = &raw mut (*c).hsps;
        for &h in hits { at = &raw mut (*at).insert(c_fn!(oracle_spliced_hits__HSPContainerNew: unsafe extern "C-unwind" fn(*mut *mut BlastHSP) -> Box<HSPContainer>)(&mut { h })).next }
        c
    }
}
unsafe fn rust_chain(context: i32, oid: i32, hits: &[*mut BlastHSP]) -> HSPChain {
    unsafe {
        let mut c = hsp_chain_new(context);
        c.oid = oid;
        c.score = hits.iter().map(|&h| (*h).score).sum();
        let mut at = &mut c.hsps;
        for &h in hits { at = &mut at.insert(container(h)).next }
        c
    }
}
impl Chains {
    unsafe fn one(s: Side, context: i32, oid: i32, hits: &[*mut BlastHSP]) -> Self {
        unsafe {
            if s == Side::C { return Chains::C(c_chain(context, oid, hits)) }
            let mut chains = HSPChains::default();
            let first = chains.add(rust_chain(context, oid, hits));
            Chains::Rust(chains, Some(first))
        }
    }
    fn c(&self) -> *mut CChain { let Chains::C(c) = self else { unreachable!() }; *c }
    fn rust(&mut self) -> &mut HSPChain { let Chains::Rust(chains, first) = self else { unreachable!() }; &mut chains[first.unwrap()] }
    fn first_container(&mut self) -> *mut HSPContainer { match self { Chains::C(c) => unsafe { (&mut **c).hsps.as_deref_mut().unwrap() }, _ => self.rust().hsps.as_deref_mut().unwrap() } }
    unsafe fn list(&self) -> Vec<ChainView<'_>> { match self { Chains::C(c) => unsafe { c_list(*c) }, Chains::Rust(chains, first) => rust_list(chains, *first) } }
    unsafe fn show(&self, o: &mut String) {
        for c in unsafe { self.list() } {
            say!(o, "chain {} {} {} {} {} {} {} {:?}", c.context, c.oid, c.score, c.count, c.pair_conf, c.adapter, c.poly_a, c.pair);
            for h in c.hits { unsafe { show_mapped(o, (&raw const *h).cast_mut()) } }
        }
    }
}
impl Drop for Chains {
    fn drop(&mut self) {
        match self {
            Chains::C(c) => unsafe { c_fn!(oracle_spliced_hits__HSPChainFree: FreeChain)(*c); },
            Chains::Rust(chains, first) => { hsp_chain_free(chains, *first); if let Some(first) = *first { assert!(chains[first].hsps.is_none()) } }
        }
    }
}
unsafe fn show_mapped(o: &mut String, h: *mut BlastHSP) {
    unsafe {
        show_hsp(o, h);
        let m = (*h).mapping();
        let edits = m.edits.as_deref().unwrap();
        say!(o, "  edges {:x} {:x} edits {:?}", m.left_edge, m.right_edge, (0..edits.num_edits as usize).map(|i| { let e = &*raw(&edits.edits).add(i); (e.query_pos, e.query_base, e.subject_base) }).collect::<Vec<_>>());
        if let Some(v) = &m.subject_overhangs { say!(o, "  overhangs {} {}", v.left_len, v.right_len) }
    }
}
#[test]
fn mapped_chains() {
    both("trimming", |s, o| unsafe {
        let t = setup(s, eBlastTypeMapping, 1, 300);
        let q = residues(s, t.blk);
        for pos in [1, 1005, 1010, 1039, 1040, 1041, 2015, 2031, 2060, 2100, 3020, 3044, 3050, 5000] { for close in [false, true] {
            let mk = || Chains::one(s, 0, 4, &[mapped(s, q, 10, 1000, 40, &[4, 9]), mapped(s, q, 50, 2000, 60, &[31]), mapped(s, q, if close { 100 } else { 110 }, 3000, if close { 10 } else { 50 }, &[5])]);
            let mut c = mk();
            say!(o, "{pos} {}", swapped!(s, hspfilter_mapper::s_find_fragment_start, oracle_hspfilter_mapper__s_FindFragmentStart, (; &HSPChain, c.rust(); *mut CChain, c.c();)));
            (*c.first_container()).hsp_mut().query.frame = -1;
            say!(o, "{}", swapped!(s, hspfilter_mapper::s_find_fragment_start, oracle_hspfilter_mapper__s_FindFragmentStart, (; &HSPChain, c.rust(); *mut CChain, c.c();)));
            if pos > 1000 { say!(o, "{}", swapped!(s, hspfilter_mapper::s_trim_chain_end_to_subj_pos, oracle_hspfilter_mapper__s_TrimChainEndToSubjPos, (; Option<&mut HSPChain>, Some(c.rust()); *mut CChain, c.c(); B pos, C -4, D -4, E -4, F t.blk.as_ref(), G t.info.as_ref()))); c.show(o) }
            drop(c);
            let mut c = mk();
            if pos < 3040 && !(close && pos > 3000) { say!(o, "{}", swapped!(s, hspfilter_mapper::s_trim_chain_start_to_subj_pos, oracle_hspfilter_mapper__s_TrimChainStartToSubjPos, (; Option<&mut HSPChain>, Some(c.rust()); *mut CChain, c.c(); B pos, C -4, D -4, E -4, F &*t.blk, G &*t.info))); c.show(o) }
        } }
    });
    both("introns closed", |s, o| unsafe {
        let t = setup(s, eBlastTypeMapping, 1, 300);
        let q = residues(s, t.blk);
        let intron_to_gap_c = c_fn!(oracle_hspfilter_mapper__s_IntronToGap: unsafe extern "C-unwind" fn(*mut HSPContainer, *mut HSPContainer, *const u8, *const ScoringOptions) -> i32);
        let so = ScoringOptions { reward: 1, penalty: -4, gap_open: 0, gap_extend: 4, no_splice_signal: -2 };
        for (dq, dt) in [(0, 0), (0, 12), (2, 2), (3, 1), (1, 3), (5, 0), (0, 29), (-4, 10), (-4, -4), (3, -3), (10, 25)] { for third in [false, true] {
            let mut v = vec![mapped(s, q, 10, 1000, 40, &[4, 9]), mapped(s, q, 50 + dq, 1040 + dt, 60, &[31])];
            if third { v.push(mapped(s, q, 130, 3000, 50, &[])) }
            let mut c = Chains::one(s, 0, 4, &v);
            let h: *mut HSPContainer = c.first_container();
            let next: *mut HSPContainer = (*h).next.as_deref_mut().unwrap();
            say!(o, "{dq} {dt} {}", if s == Side::C { intron_to_gap_c(h, next, q.as_ptr(), &so) } else { s_intron_to_gap(&mut *h, q, &so) });
            c.show(o);
        } }
    });
    both("lists of chains", |s, o| unsafe {
        type Compare = unsafe extern "C-unwind" fn(*const *mut CChain, *const *mut CChain) -> i32;
        type Insert = unsafe extern "C-unwind" fn(*mut *mut CChain, *mut CChain, u8) -> i32;
        let mut g = Rng(50);
        let q = random(&mut g, 300, false);
        for duplicates in [0, 1] {
            for best in [false, true] {
                let mut l = if s == Side::C { Chains::C(null_mut()) } else { Chains::Rust(HSPChains::default(), None) };
                for _ in 0..60 {
                    let (oid, hits) = (g.range(0, 3), [mapped(s, &q, 10, g.range(100, 102), g.range(20, 25), &[])]);
                    match &mut l {
                        Chains::C(l) => {
                            let c = c_chain(0, oid, &hits);
                            if !l.is_null() { say!(o, "{} {}", c_fn!(oracle_hspfilter_mapper__s_CompareChainsByOid: Compare)(&c, l), c_fn!(oracle_hspfilter_mapper__s_CompareChainsByScore: Compare)(&c, l)) }
                            say!(o, "{}", if best { c_fn!(oracle_hspfilter_mapper__s_HSPChainListInsertOne: Insert)(l, c, duplicates) } else { c_fn!(oracle_hspfilter_mapper__s_HSPChainListInsertOne_OLD: Insert)(l, c, duplicates) });
                        }
                        Chains::Rust(chains, l) => {
                            let c = chains.add(rust_chain(0, oid, &hits));
                            if let Some(l) = *l { say!(o, "{} {}", s_compare_chains_by_oid(&chains[c], &chains[l]), s_compare_chains_by_score(&chains[c], &chains[l])) }
                            say!(o, "{}", if best { s_hsp_chain_list_insert_one(chains, l, c, duplicates) } else { s_hsp_chain_list_insert_one_old(chains, l, c, duplicates) });
                        }
                    }
                    l.show(o);
                }
            }
        }
        for _ in 0..500 {
            /// NCBI's Pairinfo
            #[repr(C)]
            struct CPair { chains: [*mut CChain; 2], distance: i32, conf: i32, score: i32, trim: [i32; 2], valid: u8 }
            let mut p = || CPair { chains: [null_mut(); 2], score: g.range(0, 2), conf: g.range(0, 2), distance: g.range(0, 2), trim: [0; 2], valid: 0 };
            let (a, b) = (p(), p());
            let any = HSPChains::default().add(hsp_chain_new(0));
            let pair = |p: &CPair| Pairinfo { first: any, second: any, distance: p.distance, conf: p.conf, score: p.score, trim_first: 0, trim_second: 0, valid_pair: 0 };
            say!(o, "{}", if s == Side::C { c_fn!(oracle_hspfilter_mapper__s_ComparePairs: unsafe extern "C-unwind" fn(*const CPair, *const CPair) -> i32)(&a, &b) } else { s_compare_pairs(&pair(&a), &pair(&b)) });
        }
        let t = setup(s, eBlastTypeMapping, 1, 100);
        let p = ManuallyDrop::new(k!(s, blast_hsp_mapper_params_new(t.x.hit.as_ref(), &*t.x.score)).unwrap());
        say!(o, "{} {} {} {} {} {:?} {}", p.hitlist_size, p.paired, p.splice, p.longest_intron, p.cutoff_score, p.cutoff_score_fun, p.cutoff_edit_dist);
    });
}
unsafe fn show_best(o: &mut String, d: &BlastHSPBestHitData) {
    for best in d.best_list.as_ref().unwrap().iter() {
        let mut p = best;
        while let Some(x) = p { say!(o, "{} {} {} {}", x.sid, x.begin, x.end, x.len); unsafe { show_hsp(o, (&raw const *x.hsp).cast_mut()) }; p = &x.next }
        say!(o, "-");
    }
}
#[test]
fn best_hits_of_profiles() {
    both("writer for profile searches", |s, o| unsafe {
        let run_c = c_fn!(oracle_hspfilter_besthit__s_BlastHSPBestHitRun_RPS: unsafe extern "C-unwind" fn(&mut BlastHSPBestHitData, *mut BlastHSPList) -> i32);
        let run = |d: &mut BlastHSPBestHitData, l: *mut BlastHSPList| if s == Side::C { run_c(d, l) } else { let mut l = l; s_blast_hsp_best_hit_run_rps(d, own(&mut l).take()) };
        for (overhang, edge) in [(0.1, 0.1), (0.25, 0.05), (0.4, 0.3)] {
            let t = setup(s, eBlastTypeRpsBlast, 2, 300);
            let p = BlastHSPBestHitParams { program: eBlastTypeRpsBlast, prelim_hitlist_size: 500, hsp_num_max: 100, overhang, score_edge: edge };
            let mut d = ManuallyDrop::new(BlastHSPBestHitData { params: Some(Box::new(p)), query_info: Box::from_raw(t.info), best_list: Some(CArray::with_defaults(2)), num_hsps: None, max_hsps: None });
            let mut g = Rng(60);
            say!(o, "{}", run(&mut d, null_mut()));
            for oid in 0..60 { for q in 0..2 {
                let v = some_hits(s, &mut g, 0, 1);
                if v.is_empty() { continue }
                say!(o, "{}", run(&mut d, list(s, oid, q, &v)));
                show_best(o, &d);
            } }
        }
        // Results that exist already are taken over.
        let t = setup(s, eBlastTypeBlastp, 2, 300);
        let p = BlastHSPBestHitParams { program: eBlastTypeBlastp, prelim_hitlist_size: 500, hsp_num_max: 100, overhang: 0.1, score_edge: 0.1 };
        // The one of C has its own nodes, so it can't be dropped
        let mut d = ManuallyDrop::new(BlastHSPBestHitData { params: Some(Box::new(p)), query_info: Box::from_raw(t.info), best_list: Some(CArray::with_defaults(2)), num_hsps: Some(CArray::new(0, 2)), max_hsps: Some(CArray::new(0, 2)) });
        let r = results(s, 61, 2, 1, 20, 100);
        for q in 0..2 { say!(o, "{}", k!(s, s_import_from_hitlist(q, &mut *d, &mut **(*r).hit_lists_ptr().add(q as usize)))) }
        say!(o, "{:?} {:?}", d.num_hsps.as_deref(), d.max_hsps.as_deref());
        show_best(o, &d);
        let t = setup(s, eBlastTypeBlastp, 2, 300);
        let b = BlastHSPBestHitOptions { overhang: 0.1, score_edge: 0.2 };
        let p = ManuallyDrop::new(k!(s, blast_hsp_best_hit_params_new(&*t.x.hit, &b, 0, 1)));
        say!(o, "{} {} {} {} {}", p.program, p.prelim_hitlist_size, p.hsp_num_max, p.overhang, p.score_edge);
        let c = BlastHSPCullingOptions { max_hits: 4 };
        let p = ManuallyDrop::new(k!(s, blast_hsp_culling_params_new(&*t.x.hit, &c, 0, 1)));
        say!(o, "{} {} {} {}", p.program, p.prelim_hitlist_size, p.hsp_num_max, p.culling_max);
    });
}
type BlastHSPBestHitOptions = blast_rs::algo::blast::core::blast_options::BlastHSPBestHitOptions;
#[test]
fn jumper_extensions() {
    both("extensions", |s, o| unsafe {
        let mut g = Rng(70);
        let mut table = [0u32; 256];
        if s == Side::C { c_fn!(oracle_jumper__s_CreateTable: unsafe extern "C-unwind" fn(*mut u32))(table.as_mut_ptr()) } else { s_create_table(&mut table) }
        say!(o, "{table:?}");
        for n in 0..1500 {
            let len = g.range(40, 260) as usize;
            let core = random(&mut g, len, false);
            let (sub, indel) = ([0., 0.02, 0.06, 0.15][n % 4], [0., 0.01, 0.03][n % 3]);
            // Both ends agree, as seeds do; the sentinels are ambiguity codes.
            let other = mutate(&mut g, &core, sub, indel, false);
            let w = random(&mut g, 8, false);
            let q = [&w[..], &core, &w[..]].concat();
            let mut t = [&w[..], &other, &w[..]].concat();
            while t.len() % 4 != 0 { t.push(0) }
            let packed: Vec<u8> = t.chunks(4).map(|c| c[0] << 6 | c[1] << 4 | c[2] << 2 | c[3]).chain([0; 16]).collect();
            let mut pad = vec![15u8; 16]; pad.extend(&q); pad.extend([15; 16]);
            let mut pt = vec![14u8; 16]; pt.extend(&t); pt.extend([14; 16]);
            let (qs, ts) = (&pad[16..], &pt[16..]);
            let (qp, tp) = (qs.as_ptr(), ts.as_ptr());
            let (ql, tl) = (q.len() as i32, t.len() as i32);
            let (mism, win) = ([5, 3, 9][n % 3], [10, 8][n % 2]);
            let (mut a, mut b, mut id, mut un) = (0, 0, 0, 0);
            say!(o, "{}", if s == Side::C { c_fn!(oracle_jumper__JumperExtendRightCompressed: FastRight)(qp, packed.as_ptr(), ql, tl, 1, -4, -4, -4, mism, win, table.as_mut_ptr(), &mut a, &mut b, &mut id, &mut un) } else { jumper_extend_right_compressed(qs, &packed, ql, tl, 1, -4, -4, -4, mism, win, &table, &mut a, &mut b, &mut id, &mut un) });
            say!(o, "{a} {b} {id} {un}");
            let left = (t.len() / 4 * 4 - 1) as i32;
            (a, b, id) = (0, 0, 0);
            say!(o, "{}", if s == Side::C { c_fn!(oracle_jumper__JumperExtendLeftCompressed: FastLeft)(qp, packed.as_ptr(), ql - 1, left, 1, -4, -4, -4, mism, win, table.as_mut_ptr(), &mut a, &mut b, &mut id) } else { jumper_extend_left_compressed(qs, &packed, ql - 1, left, 1, -4, -4, -4, mism, win, &table, &mut a, &mut b, &mut id) });
            // Nothing found: C subtracts a null pointer and returns part of an address, and this one nothing.
            if a.abs() > 1000 { a = 0 }
            say!(o, "{a} {b} {id}");
            for right in [true, false] {
                (a, b, id, un) = (0, 0, 0, 0);
                let j = jumper_default.as_ptr().cast_mut();
                macro_rules! extend { ($q:expr, $t:expr, $table:expr, $j:expr, $e:expr, $right:expr, $left:expr) => { if right { $right($q, $t, ql, tl, 1, -4, -4, -4, mism, win, $table, &mut a, &mut b, $e, &mut id, (n % 2) as u8, &mut un, $j) }
                    else { $left($q, $t, ql - 1, left, 1, -4, -4, -4, mism, win, $table, &mut a, &mut b, $e, &mut id, $j) } } }
                let (r, ops) = if s == Side::C {
                    let e = c_fn!(oracle_jumper__JumperPrelimEditBlockNew: gaps::NewJumper)(200);
                    let r = extend!(qp, packed.as_ptr(), table.as_mut_ptr(), j, e, c_fn!(oracle_jumper__JumperExtendRightCompressedWithTraceback: PackedRight), c_fn!(oracle_jumper__JumperExtendLeftCompressedWithTraceback: PackedLeft));
                    let ops = std::slice::from_raw_parts((*e).edit_ops, (*e).num_ops as usize).to_vec();
                    c_fn!(oracle_jumper__JumperPrelimEditBlockFree: gaps::FreeJumper)(e);
                    (r, ops)
                } else {
                    let mut e = JumperPrelimEditBlock::default();
                    (extend!(qs, &packed, &table, &jumper_default, &mut e, jumper_extend_right_compressed_with_traceback, jumper_extend_left_compressed_with_traceback), e.edit_ops)
                };
                say!(o, "{r} {a} {b} {id} {un} {ops:?}");
                macro_rules! extend { ($q:expr, $t:expr, $e:expr, $right:expr, $left:expr) => { if right { $right($q, $t, ql, tl, 1, -4, -4, -4, mism, win, &mut a, &mut b, $e, (n % 2) as u8) } else { $left($q, $t, ql - 1, left, 1, -4, -4, -4, mism, win, &mut a, &mut b, $e) } } }
                let (r, ops) = if s == Side::C {
                    let e = c_fn!(oracle_gapinfo__GapPrelimEditBlockNew: gaps::New)();
                    let r = extend!(qp, tp, e, c_fn!(oracle_jumper__JumperExtendRight: ExtendRight), c_fn!(oracle_jumper__JumperExtendLeft: ExtendLeft));
                    let ops = gaps::block(e);
                    c_fn!(oracle_gapinfo__GapPrelimEditBlockFree: gaps::Free)(e);
                    (r, ops)
                } else {
                    let mut e = GapPrelimEditBlock::default();
                    (extend!(qs, ts, &mut e, jumper_extend_right, jumper_extend_left), gaps::ops(&e.edit_ops))
                };
                say!(o, "{r} {a} {b} {ops:?}");
            }
        }
    });
}
#[test]
fn word_counts() {
    use blast_rs::algo::blast::core::{blast_nalookup, blast_options::LookupTableOptions, blast_seqsrc::BlastSeqSrc};
    both("words of 16 in the database", |s, o| unsafe {
        let mut g = Rng(80);
        let q = random(&mut g, 4000, false);
        let mut seqs: Vec<Vec<u8>> = (0..40).map(|_| random(&mut g, 700, false)).collect();
        for k in 0..30 { let a = 50 * k; for v in &mut seqs[..k % 9 + 1] { v.extend(&q[a..a + 48]) } }
        let words: std::collections::BTreeSet<usize> = seqs.iter().flat_map(|v| v.windows(16).map(|w| w.iter().fold(0usize, |a, &c| a << 2 | c as usize)).collect::<Vec<_>>()).collect();
        let (blk, _info) = setup_queries(s, eBlastTypeBlastn, &[q]);
        let mut lt: BlastMBLookupTable = std::mem::zeroed();
        // As BlastMBLookupTableNew sets it up for this width, without the 16 GB hash table.
        (lt.word_length, lt.lut_word_length, lt.hashsize, lt.pv_array_bts) = (18, 16, 1 << 32, 5);
        // both sides read it through this pointer, and nobody frees it
        let pv = CArray::new(0u32, 1 << 27);
        let mut lt = std::mem::ManuallyDrop::new(lt);
        lt.pv_array = Some(CArray::from_raw(pv.raw()));
        let mut l = null_mut();
        for (a, b) in [(0, 1500), (1600, 1610), (1700, 3999), (4001, 8000)] { add_range(s, &mut l, a, b); }
        type FillPv = unsafe extern "C-unwind" fn(*const BLAST_SequenceBlk, *const BlastSeqLoc, *mut BlastMBLookupTable, *const LookupTableOptions) -> i16;
        type CountWords = unsafe extern "C-unwind" fn(*const BlastSeqSrc, *mut BlastMBLookupTable, *mut u8, u8) -> i16;
        let options = LookupTableOptions::default();
        say!(o, "{}", match s { Side::C => c_fn!(oracle_blast_nalookup__s_FillPV: FillPv)(blk, l, &mut *lt, &options), Side::Rust => blast_nalookup::s_fill_pv(&*blk, l.as_ref(), &mut lt, &options) });
        say!(o, "{}", pv.iter().map(|x| x.count_ones()).sum::<u32>());
        let mut counts = vec![0u8; 1 << 31];
        let mut db = Db { seqs, protein: false, side: s, source: Source::Plain };
        let src = source(s, &mut db);
        let mut count = |src: *const BlastSeqSrc, counts: &mut [u8], max| match s {
            Side::C => c_fn!(oracle_blast_nalookup__s_ScanSubjectForWordCounts: CountWords)(src, &mut *lt, counts.as_mut_ptr(), max),
            Side::Rust => blast_nalookup::s_scan_subject_for_word_counts(src.as_ref(), &lt, counts, max),
        };
        for max in [2, 5] { say!(o, "{}", count(src, &mut counts, max)); say!(o, "{:?}", words.iter().map(|&w| counts[w / 2]).filter(|&c| c > 0).collect::<Vec<_>>()) }
        say!(o, "{}", count(null(), &mut counts, 3));
        free_source(s, src);
    });
}
/// The positions of words in a subject, for the ends of reads
#[test]
fn subject_index() {
    use blast_rs::algo::blast::core::jumper::*;
    type New = unsafe extern "C-unwind" fn(*const BLAST_SequenceBlk, i32, i32) -> *mut c_void;
    type Start = unsafe extern "C-unwind" fn(*mut c_void, i32, i32, i32) -> *mut c_void;
    type Move = unsafe extern "C-unwind" fn(*mut c_void) -> i32;
    type Free = unsafe extern "C-unwind" fn(*mut c_void) -> *mut c_void;
    both("index of a subject", |s, o| unsafe {
        let mut g = Rng(91);
        for length in [7, 60, 300, 1500, 12000] {
            let packed: Vec<u8> = (0..length / 4 + 1).map(|_| g.below(256) as u8).collect();
            let mut block = Lent::new(&packed, length);
            let (mut c, mut rust) = (null_mut(), None);
            match s {
                Side::C => c = c_fn!(oracle_jumper__SubjectIndexNew: New)(block.get(s), 1000, 4),
                Side::Rust => rust = Some(subject_index_new(block.get(s), 1000, 4)),
            }
            for _ in 0..600 {
                let (word, from, back) = (g.below(256) as i32, g.below(length as u64) as i32, g.below(2) == 1);
                let to = if back { 1.max(from - 500) } else { length.min(from + 500) };
                let mut found = vec![];
                match s {
                    Side::C => {
                        let it = c_fn!(oracle_jumper__SubjectIndexIteratorNew: Start)(c, word, from, to);
                        let next = if back { c_fn!(oracle_jumper__SubjectIndexIteratorPrev: Move) } else { c_fn!(oracle_jumper__SubjectIndexIteratorNext: Move) };
                        while { found.push(next(it)); *found.last().unwrap() >= 0 } {}
                        c_fn!(oracle_jumper__SubjectIndexIteratorFree: Free)(it);
                    }
                    Side::Rust => {
                        let mut it = subject_index_iterator_new(rust.as_deref(), word, from, to);
                        let next = if back { subject_index_iterator_prev } else { subject_index_iterator_next };
                        while { found.push(next(it.as_mut())); *found.last().unwrap() >= 0 } {}
                    }
                }
                say!(o, "{length} {word} {from} {to} {found:?}");
            }
            if let Side::C = s { c_fn!(oracle_jumper__SubjectIndexFree: Free)(c); }
        }
    });
}
/// BlastChooseNucleotideScanSubject lacks an `else`, so no search ever gets this scanner; here it is called directly.
#[test]
fn unreachable_scanner() {
    use blast_rs::algo::blast::core::{blast_nascan::*, lookup_wrap::*};
    both("words of 9, every position", |s, o| unsafe {
        let mut g = Rng(90);
        let mut t = setup(s, eBlastTypeBlastn, 1, 14000);
        t.x.blastn().lookup(false, 0., 9);
        let (mut segs, mut mask, mut sbp, mut lut, mut msg) = (None, None, null_mut(), null_mut::<LookupTableWrap>(), Messages::new(s));
        (*t.x.qsup).filter_string = Some(c"F".into());
        say!(o, "{}", with_messages!(s, blast_setup::blast_main_set_up, oracle_blast_setup__BLAST_MainSetUp, (A eBlastTypeBlastn, B &*t.x.qsup, C &*t.x.score, D &mut *t.blk, E &mut *t.info, F 1.0, G Some(&mut segs), H Some(&mut mask), I own(&mut sbp); mut msg; J None)));
        say!(o, "{}", with_messages!(s, lookup_wrap::lookup_table_wrap_init, oracle_lookup_wrap__LookupTableWrapInit, (A t.blk.as_mut(), B &*t.x.lut, C t.x.qsup.as_ref(), D segs.as_deref(), E &*sbp, F own(&mut lut), G None; msg; H None)));
        give_back(s, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, segs);
        give_back(s, blast_oracle::generated::oracle_blast_filter__BlastMaskLocFree as _, mask);
        let m = &mut *(*lut).table_ptr::<BlastMBLookupTable>();
        say!(o, "{} {} {} {}", (*lut).lut_type(), m.lut_word_length, m.scan_step, m.longest_chain);
        k!(s, blast_choose_nucleotide_scan_subject(&mut *lut));
        let any = if let Side::C = s { blast_oracle::generated::oracle_blast_nascan__s_MBScanSubject_Any } else { s_mb_scan_subject_any as *const () as *const c_void };
        assert!(m.scansub_callback.is_some_and(|f| std::ptr::eq(f as *const c_void, any)));
        let packed: Vec<u8> = (0..600).map(|_| g.below(256) as u8).collect();
        let mut b = Lent::new(&packed, 2360);
        let mut total = 0;
        for n in 0..200 {
            let start = g.range(0, 2300);
            let mut range = [start, g.range(start, 2351)];
            let max = m.longest_chain + if n % 2 == 0 { 5000 } else { g.range(0, 50) };
            let mut v = vec![BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: 7, s_off: 7 } }; (max + m.longest_chain + 9) as usize];
            loop {
                let f: NaScan = if s == Side::C { c_fn!(oracle_blast_nascan__s_MBScanSubject_9_1: NaScan) } else { s_mb_scan_subject_9_1 };
                let k = scan_na(s, f, &*lut, b.get(s), &mut v, max, &mut range);
                say!(o, "{k} {range:?} {:?}", v[..k as usize].iter().map(|p| (p.qs_offsets.q_off, p.qs_offsets.s_off)).collect::<Vec<_>>());
                total += k;
                if k == 0 || range[0] > range[1] { break }
            }
        }
        assert!(total > 1000);
    });
}
type NaScan = fn(&blast_rs::algo::blast::core::lookup_wrap::LookupTableWrap, &BLAST_SequenceBlk, &mut [BlastOffsetPair], i32, &mut [i32; 2]) -> i32;
/// Calls a scanner of nucleotide words, which for NCBI's side is one of NCBI's: it takes pointers
unsafe fn scan_na(s: Side, f: NaScan, lut: &blast_rs::algo::blast::core::lookup_wrap::LookupTableWrap, subject: &BLAST_SequenceBlk, pairs: &mut [BlastOffsetPair], max: i32, range: &mut [i32; 2]) -> i32 {
    type CNaScan = unsafe extern "C-unwind" fn(&blast_rs::algo::blast::core::lookup_wrap::LookupTableWrap, &BLAST_SequenceBlk, *mut BlastOffsetPair, i32, *mut i32) -> i32;
    match s {
        Side::C => unsafe { std::mem::transmute::<NaScan, CNaScan>(f)(lut, subject, pairs.as_mut_ptr(), max, range.as_mut_ptr()) },
        Side::Rust => f(lut, subject, pairs, max, range),
    }
}
fn no_scanner(_: &blast_rs::algo::blast::core::lookup_wrap::LookupTableWrap, _: &BLAST_SequenceBlk, _: &mut [BlastOffsetPair], _: i32, _: &mut [i32; 2]) -> i32 { panic!("not chosen") }
#[test]
fn batch_emptied() {
    both("a batch", |s, o| unsafe {
        let lists = || (0..5).map(|i| list(s, i, 0, &[hit(s, 0, 30, 1, 2, 30, 1.)]));
        let left = match s {
            Side::C => {
                #[repr(C)]
                struct CBatch { n: i32, lists: *mut *mut BlastHSPList }
                let mut v: Vec<_> = lists().collect();
                let mut b = CBatch { lists: v.as_mut_ptr(), n: v.len() as i32 };
                c_fn!(oracle_blast_hspstream__Blast_HSPStreamResultBatchReset: unsafe extern "C-unwind" fn(*mut CBatch))(&mut b);
                b.n as usize
            }
            Side::Rust => {
                // The lists first, as above, so that the traces are the same
                let mut b = BlastHSPStreamResultBatch { hsplist_array: lists().map(|l| Box::from_raw(l)).collect() };
                blast_hsp_stream_result_batch_reset(&mut b);
                b.hsplist_array.len()
            }
        };
        say!(o, "{left}");
    });
}
/// The place of a function in a list of NCBI's or the port's
macro_rules! which {
    ($s:expr, $f:expr; $($sym:ident $rust:path),*) => {{
        let all: Vec<usize> = match $s { Side::C => vec![$(blast_oracle::generated::$sym as *const () as usize),*], Side::Rust => vec![$($rust as *const () as usize),*] };
        $f.map(|f| all.iter().position(|&a| a == f as usize).expect("a function of the list"))
    }};
}
/// The functions chosen to look up and extend words
unsafe fn extension(s: Side, lut: &blast_rs::algo::blast::core::lookup_wrap::LookupTableWrap) -> String {
    use blast_rs::algo::blast::core::na_ungapped::*;
    unsafe {
        let extend = match lut.lut_type() {
            eMBLookupTable => (*lut.table_ptr::<BlastMBLookupTable>()).extend_callback,
            eSmallNaLookupTable => (*lut.table_ptr::<BlastSmallNaLookupTable>()).extend_callback,
            eNaHashLookupTable => None,
            _ => (*lut.table_ptr::<BlastNaLookupTable>()).extend_callback,
        };
        let extend = which!(s, extend; oracle_na_ungapped__s_BlastNaExtend s_blast_na_extend, oracle_na_ungapped__s_BlastNaExtendAligned s_blast_na_extend_aligned, oracle_na_ungapped__s_BlastNaExtendDirect s_blast_na_extend_direct,
            oracle_na_ungapped__s_BlastSmallNaExtend s_blast_small_na_extend, oracle_na_ungapped__s_BlastSmallNaExtendAlignedOneByte s_blast_small_na_extend_aligned_one_byte);
        let lookup = which!(s, lut.lookup_callback; oracle_na_ungapped__s_MBLookup s_mb_lookup, oracle_na_ungapped__s_SmallNaLookup s_small_na_lookup, oracle_na_ungapped__s_NaLookup s_na_lookup);
        format!("lookup {lookup:?} extend {extend:?}")
    }
}
/// The scanners for tables of protein words, and for the hash table of Magic-BLAST
#[test]
fn chosen_scanners() {
    use blast_rs::algo::blast::core::{blast_aalookup::*, blast_aascan::*, blast_nascan::*, lookup_wrap::*};
    let kinds = std::cell::RefCell::new(std::collections::BTreeSet::new());
    both("proteins", |s, o| unsafe {
        for (len, word, threshold) in [(200, 3, 11.), (30000, 3, 11.), (120000, 3, 11.), (200, 2, 0.), (300, 6, 21.), (300, 5, 19.)] {
            let mut t = setup(s, eBlastTypeBlastp, 1, len);
            t.x.lookup(false, threshold, word);
            let (mut segs, mut mask, mut sbp, mut lut, mut msg) = (None, None, null_mut(), null_mut::<LookupTableWrap>(), Messages::new(s));
            (*t.x.qsup).filter_string = Some(c"F".into());
            with_messages!(s, blast_setup::blast_main_set_up, oracle_blast_setup__BLAST_MainSetUp, (A eBlastTypeBlastp, B &*t.x.qsup, C &*t.x.score, D &mut *t.blk, E &mut *t.info, F 1.0, G Some(&mut segs), H Some(&mut mask), I own(&mut sbp); mut msg; J None));
            say!(o, "{}", with_messages!(s, lookup_wrap::lookup_table_wrap_init, oracle_lookup_wrap__LookupTableWrapInit, (A t.blk.as_mut(), B &*t.x.lut, C t.x.qsup.as_ref(), D segs.as_deref(), E &*sbp, F own(&mut lut), G None; msg; H None)));
            give_back(s, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, segs);
            give_back(s, blast_oracle::generated::oracle_blast_filter__BlastMaskLocFree as _, mask);
            k!(s, blast_choose_protein_scan_subject(&mut *lut));
            let f = if (*lut).lut_type() == eAaLookupTable { (*(*lut).table_ptr::<BlastAaLookupTable>()).scansub_callback } else if s == Side::C { (*(*lut).table_ptr::<BlastCompressedAaLookupTable>().cast::<CCompressedAaLookupTable>()).scansub_callback } else { (*(*lut).table_ptr::<BlastCompressedAaLookupTable>()).scansub_callback };
            let f = which!(s, f; oracle_blast_aascan__s_BlastAaScanSubject s_blast_aa_scan_subject, oracle_blast_aascan__s_BlastSmallAaScanSubject s_blast_small_aa_scan_subject, oracle_blast_aascan__s_BlastCompressedAaScanSubject s_blast_compressed_aa_scan_subject);
            say!(o, "{len} {word} {} {f:?}", (*lut).lut_type());
            kinds.borrow_mut().insert(f);
            give_back(s, blast_oracle::generated::oracle_lookup_wrap__LookupTableWrapFree as _, own(&mut lut).take());
        }
    });
    assert_eq!(kinds.borrow().len(), 3);
    both("hash table", |s, o| unsafe {
        let mut table: BlastNaHashLookupTable = std::mem::zeroed();
        let mut lut = std::mem::ManuallyDrop::new(LookupTableWrap::from_raw(eNaHashLookupTable, (&raw mut table).cast()));
        k!(s, s_na_hash_choose_scan_subject(&mut lut));
        k!(s, blast_choose_na_extend(&mut lut));
        let f = which!(s, table.scansub_callback; oracle_blast_nascan__s_BlastNaHashScanSubject_Any s_blast_na_hash_scan_subject_any);
        say!(o, "{f:?} {}", extension(s, &lut));
    });
}
/// Every table and scanner for nucleotide words, over random stretches of random subjects.
#[test]
fn all_nucleotide_scanners() {
    use blast_rs::algo::blast::core::lookup_wrap::*;
    let mut kinds = std::collections::BTreeSet::new();
    for (len, lower) in [(150, None), (600, None), (1500, None), (4000, None), (12000, None), (28000, None), (100000, None), (42000, Some((1000, 40999)))] {
        for word in 4..=20 { for template in [0, 16, 18, 21] {
            if template > 0 && (word != 11 && word != 12 || len > 12000) || len == 100000 && word % 3 != 2 { continue }
            for kind in 0..if template > 0 { 3 } else { 1 } {
                let seen = std::cell::RefCell::new((0, 0, 0));
                both("scanner", |s, o| unsafe {
                    let mut g = Rng(len as u64 * 31 + word as u64);
                    let mut t = setup(s, eBlastTypeBlastn, 1, len);
                    t.x.blastn().lookup(word >= 12 || template > 0, 0., word);
                    if template > 0 { t.x.template(template, kind); }
                    if let Some((a, b)) = lower { let m = Box::into_raw(k!(s, blast_mask_loc_new(2))); for i in 0..2 { add_range(s, slot(m, i), a, b); } set_lower(s, t.blk, m) }
                    let (mut segs, mut mask, mut sbp, mut lut, mut msg) = (None, None, null_mut(), null_mut::<LookupTableWrap>(), Messages::new(s));
                    (*t.x.qsup).filter_string = Some(c"F".into());
                    with_messages!(s, blast_setup::blast_main_set_up, oracle_blast_setup__BLAST_MainSetUp, (A eBlastTypeBlastn, B &*t.x.qsup, C &*t.x.score, D &mut *t.blk, E &mut *t.info, F 1.0, G Some(&mut segs), H Some(&mut mask), I own(&mut sbp); mut msg; J None));
                    say!(o, "{}", with_messages!(s, lookup_wrap::lookup_table_wrap_init, oracle_lookup_wrap__LookupTableWrapInit, (A t.blk.as_mut(), B &*t.x.lut, C t.x.qsup.as_ref(), D segs.as_deref(), E &*sbp, F own(&mut lut), G None; msg; H None)));
                    give_back(s, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, segs);
                    give_back(s, blast_oracle::generated::oracle_blast_filter__BlastMaskLocFree as _, mask);
                    let other: NaScan = no_scanner;
                    let set = |choose: bool| match (*lut).lut_type() {
                        eMBLookupTable => { let l = &mut *(*lut).table_ptr::<BlastMBLookupTable>(); l.scansub_callback = Some(other); if choose { k!(s, s_mb_choose_scan_subject(&mut *lut)) } (*(*lut).table_ptr::<BlastMBLookupTable>()).scansub_callback }
                        eSmallNaLookupTable => { let l = &mut *(*lut).table_ptr::<BlastSmallNaLookupTable>(); l.scansub_callback = Some(other); if choose { k!(s, s_small_na_choose_scan_subject(&mut *lut)) } (*(*lut).table_ptr::<BlastSmallNaLookupTable>()).scansub_callback }
                        _ => { let l = &mut *(*lut).table_ptr::<BlastNaLookupTable>(); l.scansub_callback = Some(other); if choose { k!(s, s_na_choose_scan_subject(&mut *lut)) } (*(*lut).table_ptr::<BlastNaLookupTable>()).scansub_callback }
                    };
                    let alone = set(true);
                    set(false);
                    k!(s, blast_choose_nucleotide_scan_subject(&mut *lut));
                    k!(s, blast_choose_na_extend(&mut *lut));
                    let (chosen, step, width, chain) = match (*lut).lut_type() {
                        eMBLookupTable => { let l = &*(*lut).table_ptr::<BlastMBLookupTable>(); (l.scansub_callback, l.scan_step, if l.discontiguous != 0 { l.template_length } else { l.lut_word_length }, l.longest_chain) }
                        eSmallNaLookupTable => { let l = &*(*lut).table_ptr::<BlastSmallNaLookupTable>(); (l.scansub_callback, l.scan_step, l.lut_word_length, l.longest_chain) }
                        _ => { let l = &*(*lut).table_ptr::<BlastNaLookupTable>(); (l.scansub_callback, l.scan_step, l.lut_word_length, l.longest_chain) }
                    };
                    assert!(chosen.unwrap() as usize == alone.unwrap() as usize && chosen.unwrap() as usize != other as usize);
                    say!(o, "{}", extension(s, &*lut));
                    *seen.borrow_mut() = ((*lut).lut_type(), width, step);
                    say!(o, "type {} step {step} width {width} chain {chain}", (*lut).lut_type());
                    let bases = 6000;
                    let mut sub = random(&mut g, bases, false);
                    let q = &residues(s, t.blk)[..1000.min(len)];
                    for _ in 0..12 { let (a, b, n) = (g.below(q.len() as u64 - 60) as usize, g.below(5900) as usize, g.range(12, 50) as usize); sub[b..b + n].copy_from_slice(&q[a..a + n]) }
                    let mut packed: Vec<u8> = sub.chunks(4).map(|c| c[0] << 6 | c[1] << 4 | c[2] << 2 | c[3]).collect();
                    packed.extend([0; 16]);
                    let mut b = Lent::new(&packed, bases as i32);
                    let any = match s {
                        Side::C => c_fn!(oracle_blast_nascan__BlastChooseNucleotideScanSubjectAny: unsafe extern "C-unwind" fn(&LookupTableWrap) -> Option<NaScan>)(&*lut),
                        Side::Rust => blast_rs::algo::blast::core::blast_nascan::blast_choose_nucleotide_scan_subject_any(&*lut),
                    };
                    for f in [chosen, any] {
                        let f = f.unwrap();
                        for n in 0..14 {
                            // Scans start at multiples of the step, as the engine's do.
                            let start = if n == 0 { 0 } else { g.range(0, 900) * if f as usize == any.unwrap() as usize { 1 } else { step } } % 5000;
                            let mut range = [start, g.range(start, bases as i32 - width)];
                            let max = chain + if n % 2 == 0 { 3000 } else { g.range(0, 90) };
                            let mut v = vec![BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: 7, s_off: 7 } }; (max + chain + 9) as usize];
                            for _ in 0..400 {
                                let k = scan_na(s, f, &*lut, b.get(s), &mut v, max, &mut range);
                                say!(o, "{k} {range:?} {:?}", v[..k as usize].iter().map(|p| (p.qs_offsets.q_off, p.qs_offsets.s_off)).collect::<Vec<_>>());
                                if k == 0 || range[0] > range[1] { break }
                            }
                        }
                    }
                    give_back(s, blast_oracle::generated::oracle_lookup_wrap__LookupTableWrapFree as _, own(&mut lut).take());
                });
                kinds.insert(*seen.borrow());
            }
        } }
    }
    println!("{} combinations of table, width and step: {kinds:?}", kinds.len());
    assert!(kinds.len() > 30);
}

/// A copy of a list of HSPs, and freeing of a structure for gapped alignments
#[test]
fn copied_lists() {
    both("copied lists", |s, o| unsafe {
        let mut g = Rng(77);
        for n in 1..40 {
            let v = some_hits(s, &mut g, 0, n);
            if v.is_empty() { continue }
            let l = list(s, n, 0, &v);
            let c = given(k!(s, blast_hsp_list_dup(Some(&*l))));
            say!(o, "{} {} {} {}", (*c).oid, (*c).hspcnt, (*c).hsp_max, (*c).allocated);
            for i in 0..(*c).hspcnt as usize { assert!(*(*c).hsps_ptr().add(i) != *(*l).hsps_ptr().add(i)); show_hsp(o, *(*c).hsps_ptr().add(i)) }
            free_list(s, l);
            free_list(s, c);
        }
        say!(o, "{}", k!(s, blast_hsp_list_dup(None)).is_none());
    });
}

/// Hit lists with missing and empty lists of HSPs, and freeing of lists and hit lists
#[test]
fn freed_hit_lists() {
    both("freed hit lists", |s, o| unsafe {
        let r = results(s, 21, 4, 1, 130, 200);
        for q in 0..4 {
            let hits = std::mem::replace(&mut *(*r).hit_lists_ptr().add(q), null_mut());
            let lists = (*hits).lists_ptr();
            let n = (*hits).hsplist_count as usize;
            say!(o, "{n} {} {}", (*hits).hsplist_current, (*hits).hsplist_max);
            for i in (q..n).step_by(q + 2) { free_list(s, *lists.add(i)); *lists.add(i) = null_mut(); }
            say!(o, "{}", k!(s, blast_hit_list_purge_null_hsp_lists(hits.as_mut())));
            let n = (*hits).hsplist_count as usize;
            for i in 0..n { show_list(o, *lists.add(i)) }
            for i in n - q..n {
                let l = *lists.add(i);
                for j in 0..(*l).hspcnt as usize { let h = (*l).hsps_ptr().add(j); free_hsp(s, *h); *h = null_mut(); }
                (*l).hspcnt = 0;
            }
            k!(s, s_blast_hit_list_purge(hits.as_mut()));
            say!(o, "{n} {}", (*hits).hsplist_count);
            if q % 2 == 1 { say!(o, "{} {} {}", k!(s, blast_hit_list_hsp_lists_free(hits.as_mut())), (*hits).hsplist_count, (*hits).lists_ptr().is_null()) }
            free_hit_list(s, hits);
        }
        free_results(s, r);
        say!(o, "{} {}", k!(s, blast_hit_list_hsp_lists_free(None)), k!(s, blast_hit_list_purge_null_hsp_lists(None)));
    });
}

/// Adding hits to the front of a list of the culling tree. Both sides only link nodes, so the ones of C are made here as well.
#[test]
fn culling_lists() {
    both("culling lists", |s, o| {
        let add_c = c_fn!(oracle_hspfilter_culling__s_AddHSPtoList: unsafe extern "C-unwind" fn(&mut Option<Box<LinkedHSP>>, Box<LinkedHSP>));
        let mut g = Rng(5);
        let mut list = None;
        for cid in 0..30 {
            let begin = g.range(0, 200);
            let y = Box::new(LinkedHSP { hsp: Box::default(), cid, sid: g.range(0, 9), begin, end: begin + 30, merit: g.range(1, 5), next: None });
            if s == Side::C { unsafe { add_c(&mut list, y) } } else { s_add_hs_pto_list(&mut list, y) }
            let mut p = &list;
            while let Some(x) = p { say!(o, "{} {} {} {} {}", x.cid, x.sid, x.begin, x.end, x.merit); p = &x.next }
            say!(o, "-");
        }
    });
}
