//! Direct comparisons of functions on alignments that no search reaches: lists and streams of
//! hits, query chunks, chains of mapped reads, ungapped jumper extensions, word counting.
#![allow(non_upper_case_globals)]
#[macro_use]
mod common;
use blast_rs::algo::blast::core::{blast_def::*, c_array::CArray, blast_hits::*, blast_itree::*, blast_nalookup::*, blast_options::*, blast_program::*, blast_query_info::*, gapinfo::*, blast_hspstream::*, split_query::*, hspfilter_besthit::*, hspfilter_culling::{LinkedHSP, s_add_hs_pto_list}, hspfilter_mapper::*, jumper::*, spliced_hits::*};
use common::messages::Messages;
use common::{Rng, gaps, search::*};
use std::ffi::c_void;
use std::mem::ManuallyDrop;
use std::fmt::Write;
use std::ptr::{null, null_mut};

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
type ExtendRight = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut i32, *mut i32, *mut gaps::Block, u8) -> i32;
type ExtendLeft = unsafe extern "C-unwind" fn(*const u8, *const u8, i32, i32, i32, i32, i32, i32, i32, i32, *mut i32, *mut i32, *mut gaps::Block) -> i32;
macro_rules! say { ($o:expr, $($t:tt)*) => { writeln!($o, $($t)*).unwrap() } }

/// An alignment without gaps.
unsafe fn hit(s: Side, context: i32, score: i32, q: i32, t: i32, len: i32, evalue: f64) -> *mut BlastHSP {
    unsafe {
        let h = k!(s, blast_hsp_new());
        (*h).context = context; (*h).score = score; (*h).evalue = evalue; (*h).num = 1;
        (*h).query = BlastSeg { frame: 0, offset: q, end: q + len, gapped_start: q + len / 2 };
        (*h).subject = BlastSeg { frame: 0, offset: t, end: t + len, gapped_start: t + len / 2 };
        h
    }
}
unsafe fn list(s: Side, oid: i32, query: i32, hits: &[*mut BlastHSP]) -> *mut BlastHSPList {
    unsafe {
        let l = k!(s, blast_hsp_list_new(0));
        (*l).oid = oid; (*l).query_index = query;
        for &h in hits { k!(s, blast_hsp_list_save_hsp(&mut *l, h)); }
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
        let r = k!(s, blast_hsp_results_new(queries));
        for q in 0..queries { for oid in 0..subjects {
            let v = some_hits(s, &mut g, q, contexts);
            if v.is_empty() { continue }
            k!(s, blast_hsp_results_insert_hsp_list(&*r, list(s, oid, q, &v).as_mut(), size));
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
unsafe fn stream(s: Side, t: &Setup, queries: i32) -> *mut blast_rs::algo::blast::core::blast_hspstream::BlastHSPStream {
    unsafe {
        let w = common::search::collector(s, t.x.hit, 0, 1, t.info, t.blk);
        k!(s, blast_hsp_stream_new(t.x.program, &*t.x.ext, 1, queries, Some(w)))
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
            let c = k!(s, s_blast_hsp_copy(&*h));
            show_hsp(o, c);
            say!(o, "{}", (&(*c).pat_info).as_ref().map_or(-1, |p| p.index));
            k!(s, blast_hsp_free(c.as_mut())); k!(s, blast_hsp_free(h.as_mut()));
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
            k!(s, blast_hsp_free(a.as_mut())); k!(s, blast_hsp_free(b.as_mut()));
        }
    });
    both("partial translation", |s, o| unsafe {
        let mut g = Rng(3);
        let code: Vec<u8> = (0..64).map(|i| 1 + (i * 7 % 24) as u8).collect();
        let raw: Vec<u8> = (0..9000).map(|_| 1 << g.below(4)).collect();
        for n in 0..120 {
            let mut b: BLAST_SequenceBlk = std::mem::zeroed();
            let len = g.range(600, 8998);
            (b.sequence_start, b.length) = (raw.as_ptr().add(1).cast_mut(), len);
            b.sequence = b.sequence_start;
            let oof = n % 3 == 0;
            let unit = if oof { 1 } else { 3 };
            let at = g.range(0, len / unit - 60);
            let h = hit(s, 0, 50, 0, at, 50, 0.);
            (*h).subject.frame = [1, 2, 3, -1, -2, -3][n % 6];
            let (mut buf, mut sub, mut l, mut sh) = (None, null_mut(), 0, 0);
            say!(o, "{}", k!(s, blast_hsp_get_partial_subject_translation(&mut b, &mut *h, oof as u8, code.as_ptr(), &mut buf, &mut sub, &mut l, &mut sh)));
            say!(o, "{l} {sh} {} {:?}", sub.offset_from(buf.as_ref().unwrap().raw()), std::slice::from_raw_parts(sub, l as usize - if oof { 2 } else { 0 }));
            show_hsp(o, h);
            if s == Side::C { let buf = std::mem::ManuallyDrop::new(buf); libc::free(buf.as_ref().unwrap().raw().cast()) }
            k!(s, blast_hsp_free(h.as_mut()));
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
            k!(s, blast_hsp_list_free(l));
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
            say!(o, "{}", k!(s, s_trim_results_by_total_hsp_limit(&*r, limit)));
            show_results(o, r);
            k!(s, blast_hsp_results_free(r));
            let r = results(s, 8, 3, 1, 25, 100);
            let mut over = [0u8; 3];
            say!(o, "{}", k!(s, s_trim_results_by_total_hsp_limit_ex(&*r, if limit == 0 { 5 } else { limit }, over.as_mut_ptr())));
            say!(o, "{over:?}");
            show_results(o, r);
            k!(s, blast_hsp_results_free(r));
        }
    });
    both("query coverage by better hits", |s, o| unsafe {
        for p in [eBlastTypeBlastp, eBlastTypeBlastn] { for level in [10, 50, 80, 101] {
            let n = if p == eBlastTypeBlastn { 2 } else { 1 };
            let t = setup(s, p, 3, 300);
            for i in 0..3 * n { (*t.info).contexts_mut()[i as usize].frame = if n == 2 && i % 2 == 1 { -1 } else { n as i8 - 1 } as _ }
            let r = results(s, 9, 3, n, 25, 100);
            say!(o, "{}", k!(s, blast_hsp_results_apply_masklevel(&*r, &*t.info, level, 2000)));
            show_results(o, r);
            k!(s, blast_hsp_results_free(r));
        } }
    });
    both("redundant hits", |s, o| unsafe {
        let mut g = Rng(10);
        let t = setup(s, eBlastTypeBlastp, 3, 300);
        let mut tree = given(k!(s, blast_interval_tree_init(0, 903, 0, 700)));
        let mut kept = vec![];
        for _ in 0..400 {
            let h = hit(s, g.range(0, 2), g.range(20, 90), g.range(0, 200), g.range(0, 300), g.range(5, 95), 0.);
            say!(o, "{}", k!(s, blast_interval_tree_num_redundant(&*tree, h, &*t.info)));
            say!(o, "{}", k!(s, blast_interval_tree_add_hsp(h, &mut *tree, &*t.info, eQueryOnly)));
            kept.push(h);
        }
        give_back(s, blast_oracle::generated::oracle_blast_itree__Blast_IntervalTreeFree as _, own(&mut tree).take());
        for h in kept { k!(s, blast_hsp_free(h.as_mut())); }
    });
    both("patterns apart", |s, o| unsafe {
        let r = results(s, 12, 1, 1, 30, 100);
        let l = &**(*r).hit_lists_ptr();
        let mut n = 0;
        for i in 0..l.hsplist_count as usize { let h = &**l.lists_ptr().add(i); for j in 0..h.hspcnt as usize { (**h.hsps_ptr().add(j)).pat_info = Some(Box::new(SPHIHspInfo { index: n % 4, length: 0 })); n += 3 } }
        let mut q: SPHIQueryInfo = *blast_rs::algo::blast::core::pattern::sphi_query_info_new();
        say!(o, "{} {}", k!(s, phi_blast_hsp_results_split(r, None)).is_none(), k!(s, phi_blast_hsp_results_split(r, Some(&q))).is_none());
        q.num_patterns = 5;
        let v = k!(s, phi_blast_hsp_results_split(r, Some(&q))).unwrap().into_raw();
        for i in 0..5 { let p = *v.add(i); if p.is_null() { say!(o, "{i} none") } else { show_results(o, p); k!(s, blast_hsp_results_free(p)); } }
        if s == Side::C { libc::free(v.cast()) } else { drop(CArray::from_raw(v)) }
        let v = k!(s, phi_blast_hsp_results_split(null(), Some(&q))).unwrap().into_raw();
        say!(o, "{}", (0..5).all(|i| (*v.add(i)).is_null()));
        if s == Side::C { libc::free(v.cast()) } else { drop(CArray::from_raw(v)) }
        k!(s, blast_hsp_results_free(r));
    });
    both("hit lists merged", |s, o| unsafe {
        for (split, gap) in [([-1, -1], 1), ([120, -1], 1), ([120, 90], 0), ([60, 60], 1)] {
            let (a, b) = (results(s, 20, 1, 2, 40, 100), results(s, 21, 1, 2, 30, 100));
            let mut sp = split;
            say!(o, "{}", k!(s, blast_hit_list_merge((*a).hit_lists_ptr(), (*b).hit_lists_ptr(), 2, sp.as_mut_ptr(), 40, gap)));
            say!(o, "{}", (*(*a).hit_lists_ptr()).is_null());
            show_results(o, b);
            say!(o, "{}", k!(s, blast_hit_list_merge((*a).hit_lists_ptr(), (*b).hit_lists_ptr(), 2, sp.as_mut_ptr(), 40, gap)));
            say!(o, "{}", k!(s, blast_hit_list_merge((*b).hit_lists_ptr(), (*a).hit_lists_ptr(), 2, sp.as_mut_ptr(), 40, gap)));
            show_results(o, a);
            k!(s, blast_hsp_results_free(a)); k!(s, blast_hsp_results_free(b));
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
            say!(o, "{} {}", k!(s, blast_hsp_stream_register_mt_lock(st, null_mut())), k!(s, blast_hsp_stream_register_mt_lock(null_mut(), null_mut())));
            let mut g = Rng(30);
            for oid in 0..40 { for q in 0..3 { let v = some_hits(s, &mut g, q, 1); if v.is_empty() { continue } let mut l = list(s, oid, q, &v); say!(o, "{}", k!(s, blast_hsp_stream_write(st, &mut l))) } }
            let mut over = [9u8; 3];
            let r = if limit == 0 { k!(s, blast_hsp_results_from_hsp_stream(st, 3, b.take().unwrap())) }
                else if ex { k!(s, blast_hsp_results_from_hsp_stream_with_limit_ex(st, 3, b.take().unwrap(), limit, over.as_mut_ptr())) }
                else { k!(s, blast_hsp_results_from_hsp_stream_with_limit(st, 3, b.take().unwrap(), limit, over.as_mut_ptr())) };
            say!(o, "{over:?}");
            show_results(o, r);
            k!(s, blast_hsp_results_free(r)); k!(s, blast_hsp_stream_free(st));
        } }
    });
    both("closing", |s, o| unsafe {
        k!(s, blast_hsp_stream_simple_close(null_mut())); k!(s, blast_hspcbs_stream_close(null_mut(), 5));
        for (worst, step) in [(-10, 0.01), (-60, 0.05), (-170, 0.1), (3, 0.004)] {
            let mut t = setup(s, eBlastTypeBlastp, 2, 300);
            t.x.hits(1e9, 5000, 0, 0);
            let st = stream(s, &t, 2);
            for oid in 0..2400 { for q in 0..=(oid % 5 == 0) as i32 {
                let e = if worst == 3 && oid < 700 { 0. } else { 10f64.powf(worst as f64 + step * oid as f64) };
                let mut l = list(s, oid, q, &[hit(s, q, 90 - oid / 100, 5, 5, 30, e)]);
                k!(s, blast_hsp_stream_write(st, &mut l));
            } }
            if step == 0.004 { k!(s, blast_hsp_stream_simple_close(st)) }
            k!(s, blast_hspcbs_stream_close(st, 500));
            for i in 0..2 { let h = &**(*(*st).results).hit_lists_ptr().add(i); say!(o, "{}", h.hsplist_count) }
            loop { let mut l = null_mut(); let r = k!(s, blast_hsp_stream_read(st, &mut l)); if r != 0 && l.is_null() { say!(o, "end {r}"); break } say!(o, "{r} {} {}", (*l).oid, (*l).query_index); k!(s, blast_hsp_list_free(l)); if r == 0 { say!(o, "eof"); break } }
            k!(s, blast_hsp_stream_free(st));
        }
    });
}
/// The block of a split query, on either side
enum Chunks { C(*mut c_void), R(SSplitQueryBlk) }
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
    fn all(&self, chunk: u32) -> Option<((usize, usize), usize, Vec<u32>, Vec<i32>, Vec<u32>)> {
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
    unsafe fn merge(&self, chunk: u32, from: *mut BlastHSPStream, to: *mut BlastHSPStream) -> i32 {
        unsafe { match self { Chunks::C(b) => c_fn!(oracle_blast_hspstream__BlastHSPStreamMerge: unsafe extern "C-unwind" fn(*mut c_void, u32, *mut BlastHSPStream, *mut BlastHSPStream) -> i32)(*b, chunk, from, to), Chunks::R(b) => blast_hsp_stream_merge(b, chunk, from, to) } }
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
                for oid in 0..30 { for q in 0..2 { let v = some_hits(s, &mut g, q, n as i32); if v.is_empty() { continue } let mut l = list(s, oid, q, &v); k!(s, blast_hsp_stream_write(part, &mut l)); } }
                say!(o, "{}", b.merge(c, part, whole));
                k!(s, blast_hsp_stream_free(part));
                show_results(o, (*whole).results);
            }
            say!(o, "{}", b.merge(0, null_mut(), whole));
            k!(s, blast_hsp_stream_free(whole));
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
unsafe fn chain(s: Side, context: i32, oid: i32, hits: &[*mut BlastHSP]) -> *mut HSPChain {
    unsafe {
        let c = k!(s, hsp_chain_new(context));
        (*c).oid = oid;
        (*c).score = hits.iter().map(|&h| (*h).score).sum();
        let mut at = &raw mut (*c).hsps;
        for &h in hits { at = &raw mut (*at).insert(k!(s, hsp_container_new(&mut Some(Box::from_raw(h))))).next }
        c
    }
}
unsafe fn show_chain(o: &mut String, mut c: *mut HSPChain) {
    unsafe { while !c.is_null() {
        say!(o, "chain {} {} {}", (*c).context, (*c).oid, (*c).score);
        for h in (*c).hits() { show_mapped(o, (&raw const *h).cast_mut()) }
        c = (*c).next;
    } }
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
        let q = std::slice::from_raw_parts((*t.blk).sequence, 300);
        for pos in [1, 1005, 1010, 1039, 1040, 1041, 2015, 2031, 2060, 2100, 3020, 3044, 3050, 5000] { for close in [false, true] {
            let mk = || chain(s, 0, 4, &[mapped(s, q, 10, 1000, 40, &[4, 9]), mapped(s, q, 50, 2000, 60, &[31]), mapped(s, q, if close { 100 } else { 110 }, 3000, if close { 10 } else { 50 }, &[5])]);
            let c = mk();
            say!(o, "{pos} {}", k!(s, s_find_fragment_start(&*c)));
            (*c).first_mut().query.frame = -1;
            say!(o, "{}", k!(s, s_find_fragment_start(&*c)));
            if pos > 1000 { say!(o, "{}", k!(s, s_trim_chain_end_to_subj_pos(c.as_mut(), pos, -4, -4, -4, t.blk.as_ref(), t.info.as_ref()))); show_chain(o, c) }
            k!(s, hsp_chain_free(c));
            let c = mk();
            if pos < 3040 && !(close && pos > 3000) { say!(o, "{}", k!(s, s_trim_chain_start_to_subj_pos(c.as_mut(), pos, -4, -4, -4, &*t.blk, &*t.info))); show_chain(o, c) }
            k!(s, hsp_chain_free(c));
        } }
    });
    both("introns closed", |s, o| unsafe {
        let t = setup(s, eBlastTypeMapping, 1, 300);
        let q = std::slice::from_raw_parts((*t.blk).sequence, 300);
        let intron_to_gap_c = c_fn!(oracle_hspfilter_mapper__s_IntronToGap: unsafe extern "C-unwind" fn(*mut HSPContainer, *mut HSPContainer, *const u8, *const ScoringOptions) -> i32);
        let so = ScoringOptions { reward: 1, penalty: -4, gap_open: 0, gap_extend: 4, no_splice_signal: -2 };
        for (dq, dt) in [(0, 0), (0, 12), (2, 2), (3, 1), (1, 3), (5, 0), (0, 29), (-4, 10), (-4, -4), (3, -3), (10, 25)] { for third in [false, true] {
            let mut v = vec![mapped(s, q, 10, 1000, 40, &[4, 9]), mapped(s, q, 50 + dq, 1040 + dt, 60, &[31])];
            if third { v.push(mapped(s, q, 130, 3000, 50, &[])) }
            let c = chain(s, 0, 4, &v);
            let h: *mut HSPContainer = (*c).hsps.as_deref_mut().unwrap();
            let next: *mut HSPContainer = (*h).next.as_deref_mut().unwrap();
            say!(o, "{dq} {dt} {}", if s == Side::C { intron_to_gap_c(h, next, q.as_ptr(), &so) } else { s_intron_to_gap(&mut *h, q.as_ptr(), &so) });
            show_chain(o, c);
            k!(s, hsp_chain_free(c));
        } }
    });
    both("lists of chains", |s, o| unsafe {
        let mut g = Rng(50);
        let q = random(&mut g, 300, false);
        for duplicates in [0, 1] {
            let mut l: *mut HSPChain = null_mut();
            for _ in 0..60 {
                let c = chain(s, 0, g.range(0, 3), &[mapped(s, &q, 10, g.range(100, 102), g.range(20, 25), &[])]);
                if !l.is_null() {
                    let (a, b) = (&raw const c, &raw const l);
                    say!(o, "{} {}", k!(s, s_compare_chains_by_oid(a.cast(), b.cast())), k!(s, s_compare_chains_by_score(a.cast(), b.cast())));
                }
                say!(o, "{}", k!(s, s_hsp_chain_list_insert_one_old(&mut l, c, duplicates)));
                show_chain(o, l);
            }
            k!(s, hsp_chain_free(l));
        }
        say!(o, "{}", k!(s, s_hsp_chain_list_insert_one_old(null_mut(), null_mut(), 0)));
        for _ in 0..500 {
            let mut p = || { let mut p: Pairinfo = std::mem::zeroed(); (p.score, p.conf, p.distance) = (g.range(0, 2), g.range(0, 2), g.range(0, 2)); p };
            let (a, b) = (p(), p());
            say!(o, "{}", k!(s, s_compare_pairs((&raw const a).cast(), (&raw const b).cast())));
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
        let run = |d: &mut BlastHSPBestHitData, l: *mut BlastHSPList| if s == Side::C { run_c(d, l) } else { s_blast_hsp_best_hit_run_rps(d, l.as_mut()) };
        for (overhang, edge) in [(0.1, 0.1), (0.25, 0.05), (0.4, 0.3)] {
            let t = setup(s, eBlastTypeRpsBlast, 2, 300);
            let p = BlastHSPBestHitParams { program: eBlastTypeRpsBlast, prelim_hitlist_size: 500, hsp_num_max: 100, overhang, score_edge: edge };
            let mut d = ManuallyDrop::new(BlastHSPBestHitData { params: Some(Box::new(p)), query_info: t.info, best_list: Some(CArray::with_defaults(2)), num_hsps: None, max_hsps: None });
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
        let mut d = ManuallyDrop::new(BlastHSPBestHitData { params: Some(Box::new(p)), query_info: t.info, best_list: Some(CArray::with_defaults(2)), num_hsps: Some(CArray::new(0, 2)), max_hsps: Some(CArray::new(0, 2)) });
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
            let (qp, tp) = (pad.as_ptr().add(16), pt.as_ptr().add(16));
            let (ql, tl) = (q.len() as i32, t.len() as i32);
            let (mism, win) = ([5, 3, 9][n % 3], [10, 8][n % 2]);
            let (mut a, mut b, mut id, mut un) = (0, 0, 0, 0);
            say!(o, "{}", k!(s, jumper_extend_right_compressed(qp, packed.as_ptr(), ql, tl, 1, -4, -4, -4, mism, win, table.as_mut_ptr(), &mut a, &mut b, &mut id, &mut un)));
            say!(o, "{a} {b} {id} {un}");
            let left = (t.len() / 4 * 4 - 1) as i32;
            (a, b, id) = (0, 0, 0);
            say!(o, "{}", k!(s, jumper_extend_left_compressed(qp, packed.as_ptr(), ql - 1, left, 1, -4, -4, -4, mism, win, table.as_mut_ptr(), &mut a, &mut b, &mut id)));
            // Nothing found: C subtracts a null pointer and returns part of an address.
            if a.abs() > 1000 { a = -1 }
            say!(o, "{a} {b} {id}");
            for right in [true, false] {
                (a, b, id, un) = (0, 0, 0, 0);
                let j = jumper_default.as_ptr().cast_mut();
                macro_rules! extend { ($e:expr, $right:expr, $left:expr) => { if right { $right(qp, packed.as_ptr(), ql, tl, 1, -4, -4, -4, mism, win, table.as_mut_ptr(), &mut a, &mut b, $e, &mut id, (n % 2) as u8, &mut un, &mut *j) }
                    else { $left(qp, packed.as_ptr(), ql - 1, left, 1, -4, -4, -4, mism, win, table.as_mut_ptr(), &mut a, &mut b, $e, &mut id, &mut *j) } } }
                let (r, ops) = if s == Side::C {
                    let e = c_fn!(oracle_jumper__JumperPrelimEditBlockNew: gaps::NewJumper)(200);
                    let r = extend!(e, c_fn!(oracle_jumper__JumperExtendRightCompressedWithTraceback: PackedRight), c_fn!(oracle_jumper__JumperExtendLeftCompressedWithTraceback: PackedLeft));
                    let ops = std::slice::from_raw_parts((*e).edit_ops, (*e).num_ops as usize).to_vec();
                    c_fn!(oracle_jumper__JumperPrelimEditBlockFree: gaps::FreeJumper)(e);
                    (r, ops)
                } else {
                    let mut e = JumperPrelimEditBlock::default();
                    (extend!(&mut e, jumper_extend_right_compressed_with_traceback, jumper_extend_left_compressed_with_traceback), e.edit_ops)
                };
                say!(o, "{r} {a} {b} {id} {un} {ops:?}");
                macro_rules! extend { ($e:expr, $right:expr, $left:expr) => { if right { $right(qp, tp, ql, tl, 1, -4, -4, -4, mism, win, &mut a, &mut b, $e, (n % 2) as u8) } else { $left(qp, tp, ql - 1, left, 1, -4, -4, -4, mism, win, &mut a, &mut b, $e) } } }
                let (r, ops) = if s == Side::C {
                    let e = c_fn!(oracle_gapinfo__GapPrelimEditBlockNew: gaps::New)();
                    let r = extend!(e, c_fn!(oracle_jumper__JumperExtendRight: ExtendRight), c_fn!(oracle_jumper__JumperExtendLeft: ExtendLeft));
                    let ops = gaps::block(e);
                    c_fn!(oracle_gapinfo__GapPrelimEditBlockFree: gaps::Free)(e);
                    (r, ops)
                } else {
                    let mut e = GapPrelimEditBlock::default();
                    (extend!(&mut e, jumper_extend_right, jumper_extend_left), gaps::ops(&e.edit_ops))
                };
                say!(o, "{r} {a} {b} {ops:?}");
            }
        }
    });
}
#[test]
fn word_counts() {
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
        say!(o, "{}", k!(s, s_fill_pv(&*blk, l.as_ref(), &mut lt, &std::mem::zeroed())));
        say!(o, "{}", pv.iter().map(|x| x.count_ones()).sum::<u32>());
        let mut counts = vec![0u8; 1 << 31];
        let mut db = Db { seqs, protein: false, side: s, source: Source::Plain };
        let src = source(s, &mut db);
        for max in [2, 5] { say!(o, "{}", k!(s, s_scan_subject_for_word_counts(src, &mut lt, counts.as_mut_ptr(), max))); say!(o, "{:?}", words.iter().map(|&w| counts[w / 2]).filter(|&c| c > 0).collect::<Vec<_>>()) }
        say!(o, "{}", k!(s, s_scan_subject_for_word_counts(null_mut(), &mut lt, counts.as_mut_ptr(), 3)));
        free_source(s, src);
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
        say!(o, "{}", with_messages!(s, blast_setup::blast_main_set_up, oracle_blast_setup__BLAST_MainSetUp, (A eBlastTypeBlastn, B &*t.x.qsup, C t.x.score, D t.blk, E &*t.info, F 1.0, G Some(&mut segs), H Some(&mut mask), I &mut sbp; mut msg; J None)));
        say!(o, "{}", with_messages!(s, lookup_wrap::lookup_table_wrap_init, oracle_lookup_wrap__LookupTableWrapInit, (A t.blk, B &*t.x.lut, C t.x.qsup, D segs.as_deref(), E &*sbp, F own(&mut lut), G null(); msg; H null_mut())));
        give_back(s, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, segs);
        give_back(s, blast_oracle::generated::oracle_blast_filter__BlastMaskLocFree as _, mask);
        let m = &mut *(*lut).lut.cast::<BlastMBLookupTable>();
        say!(o, "{} {} {} {}", (*lut).lut_type, m.lut_word_length, m.scan_step, m.longest_chain);
        k!(s, blast_choose_nucleotide_scan_subject(&*lut));
        let any = if let Side::C = s { blast_oracle::generated::oracle_blast_nascan__s_MBScanSubject_Any } else { s_mb_scan_subject_any as *const () as *const c_void };
        assert!(m.scansub_callback.is_some_and(|f| std::ptr::eq(f as *const c_void, any)));
        let packed: Vec<u8> = (0..600).map(|_| g.below(256) as u8).collect();
        let mut b: BLAST_SequenceBlk = std::mem::zeroed();
        (b.sequence, b.length) = (packed.as_ptr().cast_mut(), 2360);
        let mut total = 0;
        for n in 0..200 {
            let start = g.range(0, 2300);
            let mut range = [start, g.range(start, 2351)];
            let max = m.longest_chain + if n % 2 == 0 { 5000 } else { g.range(0, 50) };
            let mut v = vec![BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: 7, s_off: 7 } }; (max + m.longest_chain + 9) as usize];
            loop {
                let k = k!(s, s_mb_scan_subject_9_1(&*lut, &b, v.as_mut_ptr(), max, range.as_mut_ptr()));
                say!(o, "{k} {range:?} {:?}", v[..k as usize].iter().map(|p| (p.qs_offsets.q_off, p.qs_offsets.s_off)).collect::<Vec<_>>());
                total += k;
                if k == 0 || range[0] > range[1] { break }
            }
        }
        assert!(total > 1000);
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
                    if let Some((a, b)) = lower { let m = Box::into_raw(k!(s, blast_mask_loc_new(2))); for i in 0..2 { add_range(s, slot(m, i), a, b); } ((*t.blk).lcase_mask, (*t.blk).lcase_mask_allocated) = (m, 1) }
                    let (mut segs, mut mask, mut sbp, mut lut, mut msg) = (None, None, null_mut(), null_mut::<LookupTableWrap>(), Messages::new(s));
                    (*t.x.qsup).filter_string = Some(c"F".into());
                    with_messages!(s, blast_setup::blast_main_set_up, oracle_blast_setup__BLAST_MainSetUp, (A eBlastTypeBlastn, B &*t.x.qsup, C t.x.score, D t.blk, E &*t.info, F 1.0, G Some(&mut segs), H Some(&mut mask), I &mut sbp; mut msg; J None));
                    say!(o, "{}", with_messages!(s, lookup_wrap::lookup_table_wrap_init, oracle_lookup_wrap__LookupTableWrapInit, (A t.blk, B &*t.x.lut, C t.x.qsup, D segs.as_deref(), E &*sbp, F own(&mut lut), G null(); msg; H null_mut())));
                    give_back(s, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, segs);
                    give_back(s, blast_oracle::generated::oracle_blast_filter__BlastMaskLocFree as _, mask);
                    k!(s, blast_choose_nucleotide_scan_subject(&*lut));
                    let (chosen, step, width, chain) = match (*lut).lut_type {
                        eMBLookupTable => { let l = &*(*lut).lut.cast::<BlastMBLookupTable>(); (l.scansub_callback, l.scan_step, if l.discontiguous != 0 { l.template_length } else { l.lut_word_length }, l.longest_chain) }
                        eSmallNaLookupTable => { let l = &*(*lut).lut.cast::<BlastSmallNaLookupTable>(); (l.scansub_callback, l.scan_step, l.lut_word_length, l.longest_chain) }
                        _ => { let l = &*(*lut).lut.cast::<BlastNaLookupTable>(); (l.scansub_callback, l.scan_step, l.lut_word_length, l.longest_chain) }
                    };
                    *seen.borrow_mut() = ((*lut).lut_type, width, step);
                    say!(o, "type {} step {step} width {width} chain {chain}", (*lut).lut_type);
                    let bases = 6000;
                    let mut sub = random(&mut g, bases, false);
                    let q = std::slice::from_raw_parts((*t.blk).sequence, 1000.min(len));
                    for _ in 0..12 { let (a, b, n) = (g.below(q.len() as u64 - 60) as usize, g.below(5900) as usize, g.range(12, 50) as usize); sub[b..b + n].copy_from_slice(&q[a..a + n]) }
                    let mut packed: Vec<u8> = sub.chunks(4).map(|c| c[0] << 6 | c[1] << 4 | c[2] << 2 | c[3]).collect();
                    packed.extend([0; 16]);
                    let mut b: BLAST_SequenceBlk = std::mem::zeroed();
                    (b.sequence, b.length) = (packed.as_mut_ptr(), bases as i32);
                    let any = k!(s, blast_choose_nucleotide_scan_subject_any(&*lut));
                    for f in [chosen, any] {
                        let f = f.unwrap();
                        for n in 0..14 {
                            // Scans start at multiples of the step, as the engine's do.
                            let start = if n == 0 { 0 } else { g.range(0, 900) * if f as usize == any.unwrap() as usize { 1 } else { step } } % 5000;
                            let mut range = [start, g.range(start, bases as i32 - width)];
                            let max = chain + if n % 2 == 0 { 3000 } else { g.range(0, 90) };
                            let mut v = vec![BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: 7, s_off: 7 } }; (max + chain + 9) as usize];
                            for _ in 0..400 {
                                let k = f(&*lut, &b, v.as_mut_ptr(), max, range.as_mut_ptr());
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
            let c = k!(s, blast_hsp_list_dup(l));
            say!(o, "{} {} {} {}", (*c).oid, (*c).hspcnt, (*c).hsp_max, (*c).allocated);
            for i in 0..(*c).hspcnt as usize { assert!(*(*c).hsps_ptr().add(i) != *(*l).hsps_ptr().add(i)); show_hsp(o, *(*c).hsps_ptr().add(i)) }
            k!(s, blast_hsp_list_free(l));
            k!(s, blast_hsp_list_free(c));
        }
        say!(o, "{}", k!(s, blast_hsp_list_dup(null())).is_null());
        say!(o, "{}", k!(s, blast_gap_align_struct_free(null_mut())).is_null());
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
            for i in (q..n).step_by(q + 2) { *lists.add(i) = k!(s, blast_hsp_list_free(*lists.add(i))); }
            say!(o, "{}", k!(s, blast_hit_list_purge_null_hsp_lists(hits.as_mut())));
            let n = (*hits).hsplist_count as usize;
            for i in 0..n { show_list(o, *lists.add(i)) }
            for i in n - q..n {
                let l = *lists.add(i);
                for j in 0..(*l).hspcnt as usize { let h = (*l).hsps_ptr().add(j); *h = k!(s, blast_hsp_free((*h).as_mut())); }
                (*l).hspcnt = 0;
            }
            k!(s, s_blast_hit_list_purge(hits.as_mut()));
            say!(o, "{n} {}", (*hits).hsplist_count);
            if q % 2 == 1 { say!(o, "{} {} {}", k!(s, blast_hit_list_hsp_lists_free(hits.as_mut())), (*hits).hsplist_count, (*hits).lists_ptr().is_null()) }
            say!(o, "{}", k!(s, blast_hit_list_free(hits)).is_null());
        }
        say!(o, "{}", k!(s, blast_hsp_results_free(r)).is_null());
        say!(o, "{} {} {}", k!(s, blast_hit_list_free(null_mut())).is_null(), k!(s, blast_hsp_list_free(null_mut())).is_null(), k!(s, blast_hsp_results_free(null_mut())).is_null());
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
