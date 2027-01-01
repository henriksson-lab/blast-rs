//! Direct comparisons of functions that no search reaches: utilities, options, messages,
//! tables. Each closure runs once against C and once against Rust and returns what it saw.
#![allow(integer_to_ptr_transmutes, unused_assignments)]
#![allow(clippy::missing_transmute_annotations)]
#[macro_use]
mod common;
use blast_rs::algo::blast::core::c_array::CText;
use blast_oracle::generated::*;
use blast_rs::algo::blast::core::{blast_def::*, blast_dynarray::*, blast_message::*, blast_options::*, blast_program::*, blast_psi_priv::*, blast_seqsrc::*, blast_stat::*, pattern::*, blast_seg::*};
use blast_rs::algo::blast::composition_adjustment::nlm_linear_algebra::Nlm_DenseMatrix;
use blast_rs::algo::blast::core::{blast_encoding::*, matrix_freq_ratios::*, lookup_util::debruijn};
use ncbi_toolkit::util::tables::raw_scoremat::*;
use common::messages::{CMessage, COrigin, Messages};
use common::{Rng, search::*};
use safe::MatrixDataC;
use std::ffi::{CStr, CString, c_char, c_void};
use std::fmt::Write;
use std::ptr::{null, null_mut};

/// Functions that are safe Rust, with the arguments of the original.
mod safe {
    #![allow(clippy::missing_safety_doc)]
    use blast_rs::algo::blast::composition_adjustment::{compo_heap as h, redo_alignment as r, compo_mode_condition as m, composition_adjustment as c, matrix_frequency_data as d, nlm_linear_algebra::Nlm_DenseMatrix};
    use blast_rs::algo::blast::core::{blast_def::BlastSeqLoc, blast_seg::SegParameters, blast_tune as t};
    use std::ffi::{CStr, c_char};
    use std::slice::{from_raw_parts as s, from_raw_parts_mut as sm};

    /// `MatrixData` of C
    #[repr(C)]
    pub struct MatrixDataC { pub matrix_dim_alloc: i32, pub matrix_dim: i32, pub hit_probability: f64, pub percent_identity: f64, pub power_matrix: *mut f64, pub prod_matrix: *mut f64 }
    impl Default for MatrixDataC { fn default() -> Self { MatrixDataC { matrix_dim_alloc: 0, matrix_dim: 0, hit_probability: 0., percent_identity: 0., power_matrix: std::ptr::null_mut(), prod_matrix: std::ptr::null_mut() } } }
    pub unsafe extern "C-unwind" fn find_hit_probability(m: *mut MatrixDataC, w: i32, p: f64, len: i32) -> i16 {
        let mut d = t::MatrixData::default();
        let r = t::s_find_hit_probability(&mut d, w, p, len);
        if r == 0 { unsafe { ((*m).matrix_dim, (*m).hit_probability) = (d.matrix_dim, d.hit_probability) } }
        r
    }

    pub unsafe extern "C-unwind" fn seq_buffer_seg(q: *mut u8, len: i32, offset: i32, p: *mut SegParameters, l: *mut *mut BlastSeqLoc) -> i16 { unsafe {
        *l = blast_rs::algo::blast::core::blast_seg::seq_buffer_seg(s(q, len as usize), offset, &mut *p).into_list().map_or(std::ptr::null_mut(), Box::into_raw);
        0
    } }

    unsafe fn dense(p: *mut *mut f64) -> Nlm_DenseMatrix<f64> {
        let mut m = Nlm_DenseMatrix::new(20, 20);
        for i in 0..20 { m[i].copy_from_slice(unsafe { s(*p.add(i), 20) }) }
        m
    }
    pub unsafe extern "C-unwind" fn matrix_entropy(p: *mut *mut f64, n: i32, a: *const f64, b: *const f64, lambda: f64) -> f64 { unsafe { c::blast_matrix_entropy(&dense(p), n, s(a, 20), s(b, 20), lambda) } }
    pub unsafe extern "C-unwind" fn target_freq_entropy(p: *mut *mut f64) -> f64 { unsafe { c::blast_target_freq_entropy(&dense(p)) } }
    pub unsafe extern "C-unwind" fn avg_score(m: *mut f64, n: i32, inc: i32, probs: *const f64) -> f64 { unsafe { c::s_calc_avg_score(s(m, 20), n, inc, s(probs, 20)) } }
    pub unsafe extern "C-unwind" fn just_scale(q: i32, t: i32, a: *const f64, b: *const f64, name: *const c_char) -> i32 { unsafe { m::s_just_scale_old_matrix(q, t, s(a, 20), s(b, 20), CStr::from_ptr(name)) as i32 } }
    pub unsafe extern "C-unwind" fn never_adjust(q: i32, t: i32, a: *const f64, b: *const f64, name: *const c_char) -> i32 { unsafe { m::s_never_adjust_matrix(q, t, s(a, 20), s(b, 20), CStr::from_ptr(name)) as i32 } }
    pub unsafe extern "C-unwind" fn joint_probs(p: *mut *mut f64, a: *mut f64, b: *mut f64, name: *const c_char) -> i32 { unsafe {
        let mut t = dense(p);
        let r = d::blast_get_joint_probs_for_matrix(&mut t, sm(a, 20), sm(b, 20), CStr::from_ptr(name));
        for i in 0..20 { sm(*p.add(i), 20).copy_from_slice(&t[i]) }
        r
    } }
    pub unsafe extern "C-unwind" fn background(name: *const c_char) -> *const f64 { unsafe { d::blast_get_matrix_background_freq(CStr::from_ptr(name)).map_or(std::ptr::null(), |f| f.as_ptr()) } }
    pub unsafe extern "C-unwind" fn entropy_new_context(e: *mut f64, l: *mut f64, n: *mut i32, p: *mut *mut f64, a: *const f64, b: *const f64) -> i32 { unsafe { c::blast_entropy_old_freq_new_context(&mut *e, &mut *l, &mut *n, &dense(p), s(a, 20), s(b, 20)) } }

    /// `BlastCompo_Alignment` and `BlastCompo_HeapRecord` of C
    #[repr(C)]
    #[derive(Clone, Copy)]
    pub struct Alignment { pub score: i32, pub matrix_adjust_rule: i32, pub query_index: i32, pub query_start: i32, pub query_end: i32, pub match_start: i32, pub match_end: i32, pub frame: i32, pub context: *mut u8, pub next: *mut Alignment }
    #[repr(C)]
    #[derive(Clone, Copy)]
    pub struct HeapRecord { pub best_evalue: f64, pub best_score: i32, pub subject_index: i32, pub these_alignments: *mut u8 }

    unsafe fn list(p: *const Alignment) -> r::AlignmentList<()> { unsafe {
        let a = p.as_ref()?;
        Some(Box::new(r::BlastCompo_Alignment { score: a.score, matrix_adjust_rule: a.matrix_adjust_rule as _, query_start: a.query_start, query_end: a.query_end, query_index: a.query_index, match_start: a.match_start, match_end: a.match_end, frame: a.frame, context: (), next: list(a.next) }))
    } }
    pub unsafe extern "C-unwind" fn are_sorted(p: *mut Alignment) -> i32 { unsafe { r::s_alignments_are_sorted(&list(p)) as i32 } }
    pub unsafe extern "C-unwind" fn list_length(p: *mut Alignment) -> i32 { unsafe { r::s_distinct_alignments_length(&list(p)) } }
    pub unsafe extern "C-unwind" fn heap_is_valid(p: *mut HeapRecord, i: i32, n: i32) -> i32 { unsafe {
        let v: Vec<_> = s(p.add(1), n as usize).iter().map(|a| h::BlastCompo_HeapRecord { best_evalue: a.best_evalue, best_score: a.best_score, subject_index: a.subject_index, these_alignments: Some(()) }).collect();
        h::s_compo_heap_is_valid(&v, i, n) as i32
    } }
}

#[track_caller]
fn both(name: &str, f: impl Fn(Side, &mut String)) {
    let run = |s: Side| { let mut o = String::new(); f(s, &mut o); o };
    let (c, r) = common::traced(name, || run(Side::C), || run(Side::Rust));
    for (i, (a, b)) in c.lines().zip(r.lines()).enumerate() { assert_eq!(a, b, "{name}: line {i}") }
    assert_eq!(c.len(), r.len(), "{name}");
    assert!(!c.is_empty(), "{name}: nothing compared");
}
macro_rules! say { ($o:expr, $($t:tt)*) => { writeln!($o, $($t)*).unwrap() } }
unsafe fn text(p: *const c_char) -> String { if p.is_null() { "NULL".into() } else { unsafe { CStr::from_ptr(p) }.to_string_lossy().into_owned() } }
/// A string of a structure, and one that is freed
fn text_of(p: &Option<CText>) -> String { p.as_ref().map_or("NULL".into(), |p| p.to_string_lossy().into_owned()) }
fn taken(p: Option<CText>) -> String { text_of(&p) }
unsafe fn loc(side: Side, r: &[(i32, i32)]) -> *mut BlastSeqLoc {
    let mut h = null_mut();
    for &(a, b) in r { unsafe { add_range(side, &mut h, a, b); } }
    h
}
unsafe fn show_loc(l: *const BlastSeqLoc) -> String {
    let mut o = String::new();
    for r in ranges(unsafe { l.as_ref() }) { write!(o, "{}-{} ", r.left, r.right).unwrap() }
    o
}
const PROGRAMS: [u32; 15] = [eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypePhiBlastp, eBlastTypePhiBlastn, eBlastTypeMapping, eBlastTypeUndefined, 1, 77];
const MATRICES: [&CStr; 12] = [c"BLOSUM62", c"BLOSUM45", c"BLOSUM50", c"BLOSUM80", c"BLOSUM90", c"PAM30", c"PAM70", c"PAM250", c"IDENTITY", c"blosum62", c"NOSUCH", c""];

/// The list of C; the port has a table of the matrices, and vectors
#[repr(C)]
struct ListNode {
    choice: u8,
    ptr: *mut c_void,
    next: *mut ListNode,
}
#[test]
fn copies() {
    both("BlastMemDup", |s, o| unsafe {
        let v: Vec<u8> = (0..100).collect();
        for n in [0, 1, 64, 100] {
            let p = k!(s, blast_mem_dup(v.as_ptr().cast(), n));
            say!(o, "{n} {:?}", if p.is_null() { None } else { Some(std::slice::from_raw_parts(p.cast::<u8>(), n)) });
            libc::free(p);
        }
        say!(o, "{}", k!(s, blast_mem_dup(null(), 5)).is_null());
    });
}
#[test]
fn genetic_code_nodes() {
    both("genetic code nodes", |s, o| {
        #[repr(C)]
        struct Node { gc_id: u32, gc_str: *mut u8 }
        #[repr(C)]
        struct Array { num_used: u32, num_allocated: u32, data: *mut Node }
        let mut g = Rng(5);
        let codes: Vec<(u32, &'static [u8; 64])> = (0..70u32).map(|i| ([1, 11, 4, 11, 90, 3][i as usize % 6] + i / 6 * 100, &*Box::leak(Box::new([(); 64].map(|_| g.below(26) as u8))))).collect();
        let ids = [0, 1, 2, 11, 111, 999, 1190, u32::MAX];
        let (nodes, found): (Vec<(u32, [u8; 64])>, Vec<Option<[u8; 64]>>) = if s == Side::C {
            let new = c_fn!(oracle_blast_dynarray__DynamicSGenCodeNodeArrayNew: unsafe extern "C-unwind" fn() -> *mut Array);
            let append = c_fn!(oracle_blast_dynarray__DynamicSGenCodeNodeArray_Append: unsafe extern "C-unwind" fn(*mut Array, Node) -> i16);
            let find = c_fn!(oracle_blast_dynarray__DynamicSGenCodeNodeArray_Find: unsafe extern "C-unwind" fn(*const Array, u32) -> *const [u8; 64]);
            let free = c_fn!(oracle_blast_dynarray__DynamicSGenCodeNodeArrayFree: unsafe extern "C-unwind" fn(*mut Array) -> *mut Array);
            unsafe {
                let a = new();
                for &(gc_id, c) in &codes { assert_eq!(append(a, Node { gc_id, gc_str: c.as_ptr().cast_mut() }), 0) }
                let r = (std::slice::from_raw_parts((*a).data, (*a).num_used as usize).iter().map(|n| (n.gc_id, *n.gc_str.cast())).collect(), ids.map(|i| find(a, i).as_ref().copied()).to_vec());
                free(a);
                r
            }
        } else {
            let mut a = vec![];
            for &(gc_id, gc_str) in &codes { dynamic_s_gen_code_node_array_append(&mut a, SGenCodeNode { gc_id, gc_str }) }
            (a.iter().map(|n| (n.gc_id, *n.gc_str)).collect(), ids.map(|i| dynamic_s_gen_code_node_array_find(&a, i).copied()).to_vec())
        };
        for n in nodes { say!(o, "{n:?}") }
        for n in found { say!(o, "{n:?}") }
    });
}
#[test]
fn mathematics() {
    both("erf, factorial, popcount", |s, o| unsafe {
        let mut g = Rng(9);
        let mut xs = vec![0., -0., 1., -1., 0.5, 1e-11, 1e-9, 2.5, 4.49, 4.5, 5.8, 6.6, 27., 28., 30., 110., 300., f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
        for _ in 0..20000 { xs.push(g.unit() * 14. - 7.); xs.push(g.real()) }
        for x in xs { say!(o, "{x} {} {} {}", hex(k!(s, blast_erf(x))), hex(k!(s, blast_erf_c(x))), hex(k!(s, erf(x)))) }
        for n in -2..200 { say!(o, "{n} {}", hex(k!(s, blast_factorial(n)))) }
        for i in 0..5000u64 { let x = if i < 33 { ((1u64 << i) - 1) as u32 } else { g.next() as u32 }; say!(o, "{}", k!(s, s_popcount(x))) }
    });
}
#[test]
fn word_index() {
    both("next index of a protein word", |s, o| unsafe {
        let mut g = Rng(12);
        for size in 2..6 {
            let mask = (1i32 << (5 * size)) - 1;
            for _ in 0..2000 {
                let word: Vec<u8> = (0..size).map(|_| (g.next() % 28) as u8).collect();
                say!(o, "{}", k!(s, compute_table_index_incremental(size, 5, mask, word.as_ptr(), g.next() as i32 & mask)));
            }
        }
    });
}
#[test]
fn programs_and_ranges() {
    both("programs", |s, o| unsafe {
        for p in PROGRAMS {
            say!(o, "{p} {} {} {}", k!(s, blast_program_is_psi_blast(p)), k!(s, blast_query_is_pssm(p)), k!(s, blast_subject_is_pssm(p)));
            let mut n: Option<CText> = None;
            say!(o, "{} {}", k!(s, blast_number2_program(p, Some(&mut n))), text_of(&n));
            let mut back = 0;
            say!(o, "{} {back}", k!(s, blast_program2_number(n.as_ref().map(CText::as_text), &mut back)));
            say!(o, "{back}");
        }
        say!(o, "{}", k!(s, blast_number2_program(1, None)));
        for t in [c"BLASTP", c"blastn", c"phiblastp", c"nonsense", c"mapper", c"rpstblastn"] { let mut n = 7; say!(o, "{} {n}", k!(s, blast_program2_number(Some(t.into()), &mut n))); say!(o, "{n}") }
        for (n, c) in [(0, 0), (1, 0), (100, 0), (100, 1), (100, 2), (100, 3), (100, 4), (101, 5), (3, 2)] { say!(o, "{}", k!(s, blast_get_translated_protein_length(n, c))) }
        let mut a = [1, 5, 9, 9, 30, 77];
        for n in -1..90 { if n >= 1 { say!(o, "{}", k!(s, b_search_int4(n, a.as_mut_ptr(), 6))) } }
    });
    both("ranges", |s, o| unsafe {
        let mut g = Rng(1);
        for _ in 0..3000 {
            let (a, b) = (g.range(0, 30), g.range(0, 30));
            let r = |g: &mut Rng, x: i32| { let n = g.range(0, 15); k!(s, s_seq_range_new(x, x + n)) };
            let (x, y) = (r(&mut g, a), r(&mut g, b));
            say!(o, "{} {} {} {} {}", x.left, x.right, y.left, y.right, k!(s, s_seq_range_intersects_with(&x, &y)));
        }
        let r: Vec<SSeqRange> = (0..20).map(|i| SSeqRange { left: 10 * i, right: 10 * i + 6 }).collect();
        for t in -3..215 { say!(o, "{} {}", k!(s, s_seq_range_array_less_than_or_equal(r.as_ptr(), 20, t)), k!(s, s_seq_range_array_less_than_or_equal(r.as_ptr(), 1, t))) }
        say!(o, "{} {}", k!(s, s_seq_range_array_less_than_or_equal(null(), 3, 4)), k!(s, s_seq_range_array_less_than_or_equal(r.as_ptr(), 0, 4)));
    });
    both("progress", |s, o| unsafe {
        let mut x = 5i32;
        let mut p = Box::into_raw(k!(s, s_blast_progress_new((&raw mut x).cast())));
        say!(o, "{} {}", (*p).stage, (*p).user_data == (&raw mut x).cast());
        (*p).stage = eTracebackSearch;
        k!(s, s_blast_progress_reset(p.as_mut()));
        say!(o, "{}", (*p).stage);
        give_back(s, blast_oracle::generated::oracle_blast_util__SBlastProgressFree as _, own(&mut p).take());
    });
}
#[test]
fn sequence_locations() {
    both("lists and masks", |s, o| unsafe {
        let free = |l| give_back(s, oracle_blast_filter__BlastSeqLocFree as _, l);
        let show = |l: &Option<Box<BlastSeqLoc>>| ranges(l.as_deref()).map(|r| format!("{}-{} ", r.left, r.right)).collect::<String>();
        let mut g = Rng(12);
        for n in 0..60 {
            let most = [20, 200][n % 2];
            let r: Vec<(i32, i32)> = (0..n / 2).map(|_| { let a = g.range(0, most); (a, a + g.range(0, 40)) }).collect();
            let mut l = loc(s, &r);
            let l = own(&mut l);
            let d = k!(s, blast_seq_loc_list_dup(l.as_deref()));
            say!(o, "{} {}| {}", k!(s, s_blast_seq_loc_len(l.as_deref())), show(l), show(&d));
            k!(s, blast_seq_loc_list_reverse(l));
            say!(o, "{}", show(l));
            for (a, b) in [(0, 0), (50, 120), (0, 100), (100, 500), (60, 61)] {
                let mut e = k!(s, blast_seq_loc_list_dup(l.as_deref()));
                k!(s, blast_seq_loc_restrict_to_interval(&mut e, a, b));
                say!(o, "{a} {b}: {}", show(&e));
                free(e);
            }
            for link in [0, 1, 7] {
                let mut e = k!(s, blast_seq_loc_list_dup(l.as_deref()));
                k!(s, blast_seq_loc_combine(&mut e, link));
                say!(o, "joined {link}: {}", show(&e));
                if e.is_some() { let i = k!(s, s_seq_loc_list_invert(e.as_deref(), 250)); say!(o, "others: {}", show(&i)); free(i); }
                k!(s, blast_seq_loc_reverse(e.as_deref_mut(), 250));
                say!(o, "reversed: {}", show(&e));
                free(e);
            }
            free(l.take()); free(d);
        }
    });
    both("masks of translated queries", |s, o| unsafe {
        let mut g = Rng(31);
        for len in [299, 300, 301] {
            let info = given(k!(s, blast_query_info_new(eBlastTypeBlastx, 2)));
            let q: Vec<Vec<u8>> = (0..2).map(|_| random(&mut g, len, false)).collect();
            let (blk, info2) = setup_queries(s, eBlastTypeBlastx, &q);
            let m = Box::into_raw(k!(s, blast_mask_loc_new(12)));
            for i in 0..2usize { *slot(m, 6 * i) = loc(s, &[(0, 14), (30, 95), (150, 151), (290, len as i32 - 1)]); }
            let d = k!(s, blast_mask_loc_dup(m.as_ref())).map_or(null_mut(), Box::into_raw);
            say!(o, "{}", k!(s, blast_mask_loc_dna_to_protein(m.as_mut(), &*info2)));
            for x in [m, d] { for i in 0..(*x).total_size as usize { say!(o, "{i}: {}", show_loc(*slot(x, i))) } }
            say!(o, "{}", k!(s, blast_mask_loc_protein_to_dna(m.as_mut(), &*info2)));
            for i in 0..12 { say!(o, "{i}: {}", show_loc(*slot(m, i))) }
            for mut x in [m, d] { give_back(s, oracle_blast_filter__BlastMaskLocFree as _, own(&mut x).take()); }
            free_info(s, info); free_info(s, info2); free_blk(s, blk);
        }
        say!(o, "{}", k!(s, blast_mask_loc_dup(None)).is_none());
    });
}
/// NCBI's function writes one byte after the end for the first of these lengths (BLAST-B065), so only ours runs
#[test]
fn long_filter_strings() {
    for n in [40, 41, 42, 120] {
        let text = CString::new(format!("L;R -d {};W -d {};", "a".repeat(27), "b".repeat(n))).unwrap();
        let mut options = None;
        assert_eq!(blast_rs::algo::blast::core::blast_filter::blast_filtering_options_from_string(eBlastTypeBlastn, Some(text.as_c_str().into()), &mut options, None), 0);
        let out = blast_rs::algo::blast::core::blast_filter::blast_filtering_options_to_string(options.as_deref());
        assert_eq!(text_of(&out), text.to_str().unwrap());
    }
}
#[test]
fn filter_strings() {
    both("parsing", |s, o| unsafe {
        for t in [c"", c" 20 64 1", c"20 64 1 ", c" 20", c"20 64", c"1 2 3 4", c"x", c" -d repeats", c"-d some/db ", c" -t 9606", c"-t 9606 ", c" -d 9606/wmasker.obinary", c"-t", c"-d", c" -x 7"] {
            let (mut a, mut b, mut c) = (-1, -1, -1);
            // Text that is no number leaves a variable unset in C.
            if t.to_bytes().iter().all(|c| b" 0123456789".contains(c)) && !t.is_empty() && t.to_bytes()[0] != b' ' { say!(o, "{t:?} {}", k!(s, s_parse_dust_options(t.into(), &mut a, &mut b, &mut c))); }
            say!(o, "{a} {b} {c}");
            let mut d: Option<CText> = None;
            say!(o, "{}", k!(s, s_parse_repeat_options(Some(t.into()), &mut d)));
            say!(o, "{}", taken(d));
            let (mut d, mut x): (Option<CText>, i32) = (None, -5);
            say!(o, "{}", k!(s, s_parse_window_masker_options(Some(t.into()), &mut d, &mut x)));
            say!(o, "{} {x}", taken(d));
        }
    });
    let strings: [&CStr; 24] = [c"F", c"T", c"L", c"D", c"m", c"m L;", c"D 20 64 1;", c"D 15 60 2", c"S 12 2.2 2.5;", c"S 10 1.8 2.1", c"R", c"R -d repeat/repeat_9606;", c"W -t 9606;", c"W -d some/path/db;", c"L;R;W -t 10090;m;", c"D;m;R -d a;W -d b", c"m F", c"mL", c"", c"X", c"S;D;", c"D 1 2 3;S 1 2 3;", c"C", c"S 10 1.8 2.1;m;"];
    both("filter strings", |s, o| unsafe {
        let mut kept = vec![];
        for p in [eBlastTypeBlastp, eBlastTypeBlastn] { for t in strings {
            let (mut f, mut msg): (Option<Box<SBlastFilterOptions>>, _) = (None, Messages::new(s));
            let st = with_messages!(s, blast_filter::blast_filtering_options_from_string, oracle_blast_filter__BlastFilteringOptionsFromString, (A p, B Some(t.into()), C &mut f; msg));
            say!(o, "{t:?} {st} {} -> {}", msg.text(), if f.is_none() { "none".into() } else { taken(k!(s, blast_filtering_options_to_string(f.as_deref()))) });
            say!(o, "{} {}", k!(s, s_blast_filter_options_no_filtering(f.as_deref())), with_messages!(s, blast_options::s_blast_filter_options_validate, oracle_blast_options__SBlastFilterOptionsValidate, (A p, B f.as_deref(); msg)));
            if f.is_some() { kept.push(f) }
        } }
        say!(o, "{}", taken(k!(s, blast_filtering_options_to_string(None))));
        // Every pair merged.
        for a in kept.iter().chain([&None]) { for b in kept.iter().chain([&None]) {
            let mut c = None;
            say!(o, "{}", k!(s, s_blast_filter_options_merge(&mut c, a.as_deref(), b.as_deref())));
            say!(o, "{}", taken(k!(s, blast_filtering_options_to_string(c.as_deref()))));
            give_back(s, oracle_blast_options__SBlastFilterOptionsFree as _, c);
        } }
        for f in kept { give_back(s, oracle_blast_options__SBlastFilterOptionsFree as _, f); }
    });
    both("filter option structures", |s, o| unsafe {
        let mut d = None;
        say!(o, "{}", k!(s, s_dust_options_new(&mut d)));
        { let d = d.as_ref().unwrap(); say!(o, "{} {} {}", d.level, d.window, d.linker); }
        give_back(s, oracle_blast_options__SDustOptionsFree as _, d);
        let mut r = None;
        say!(o, "{}", k!(s, s_repeat_filter_options_new(&mut r)));
        say!(o, "{}", text_of(&r.as_ref().unwrap().database));
        for t in [c"one", c"another/longer/path", c""] { say!(o, "{}", k!(s, s_repeat_filter_options_reset_db(&mut r, Some(t.into())))); say!(o, "{}", text_of(&r.as_ref().unwrap().database)) }
        give_back(s, oracle_blast_options__SRepeatFilterOptionsFree as _, r);
        let mut w = None;
        say!(o, "{}", k!(s, s_window_masker_options_new(&mut w)));
        { let w = w.as_ref().unwrap(); say!(o, "{} {}", w.taxid, text_of(&w.database)); }
        for t in [Some(c"one"), Some(c"two"), None] { say!(o, "{}", k!(s, s_window_masker_options_reset_db(&mut w, t.map(|t| t.into())))); say!(o, "{}", text_of(&w.as_ref().unwrap().database)) }
        give_back(s, oracle_blast_options__SWindowMaskerOptionsFree as _, w);
        let mut q = None;
        say!(o, "{}", k!(s, s_read_quality_options_new(&mut q)));
        { let q = q.as_ref().unwrap(); say!(o, "{} {}", q.frac_ambig, q.entropy); }
        give_back(s, oracle_blast_options__SReadQualityOptionsFree as _, q);
    });
}
#[test]
fn search_options() {
    both("options of every program", |s, o| unsafe {
        for p in PROGRAMS {
            if p == 77 || p == 0 || p == 1 { continue }
            let mut x = Opts { lut: null_mut(), qsup: null_mut(), word: null_mut(), ext: null_mut(), hit: null_mut(), score: null_mut(), eff: null_mut(), psi: null_mut(), db: null_mut(), side: s, program: p };
            say!(o, "{p}: {}", k!(s, blast_init_default_options(p, own(&mut x.lut), own(&mut x.qsup), own(&mut x.word), own(&mut x.ext), own(&mut x.hit), own(&mut x.score), own(&mut x.eff), own(&mut x.psi), own(&mut x.db))));
            for (f, strand) in [(None, 0), (Some(c"T"), 1), (Some(c"L;m;"), 2), (Some(c"D"), 3), (Some(c"F"), 9)] {
                say!(o, "{}", k!(s, blast_fill_query_set_up_options(&mut *x.qsup, p, f.map(|f| f.into()), strand)));
                say!(o, "{} {}", text_of(&(*x.qsup).filter_string), (*x.qsup).strand_option);
            }
            let mut sp = [7i64, 9];
            let fill: unsafe extern "C-unwind" fn(*mut BlastEffectiveLengthsOptions, i32, i64, *mut i64, i32) -> i16 = c_fn!(oracle_blast_options__BLAST_FillEffectiveLengthsOptions: _);
            say!(o, "{}", k!(s, blast_effective_lengths_options_is_search_space_set(x.eff.as_ref())));
            say!(o, "{}", if s == Side::C { fill(x.eff, 5, 1000, sp.as_mut_ptr(), 2) } else { blast_fill_effective_lengths_options(&mut *x.eff, 5, 1000, &sp) });
            let e = &*x.eff;
            say!(o, "{} {} {} {:?}", e.db_length, e.dbseq_num, e.num_searchspaces, std::slice::from_raw_parts(*(&raw const e.searchsp_eff).cast::<*const i64>(), e.num_searchspaces as usize));
            say!(o, "{}", k!(s, blast_effective_lengths_options_is_search_space_set(x.eff.as_ref())));
            x.culling(3).best_hit(0.1, 0.2).subject_best_hit();
            say!(o, "{}", k!(s, blast_hsp_subject_best_hit_options_validate((&(*x.hit).hsp_filt_opt).as_ref().unwrap())));
            for (i, bad) in [(0, 0.), (1, -1.), (2, 0.)] {
                let mut m = Messages::new(s);
                if i == 1 { (*x.psi).pseudo_count = -3 }
                if i == 2 { (*x.psi).pseudo_count = 0; (*x.psi).inclusion_ethresh = bad }
                say!(o, "{} {}", with_messages!(s, blast_options::psi_blast_options_validate, oracle_blast_options__PSIBlastOptionsValidate, (A x.psi.as_ref(); m)), m.text());
            }
            say!(o, "{}", with_messages!(s, blast_options::psi_blast_options_validate, oracle_blast_options__PSIBlastOptionsValidate, (A None; Messages::new(s))));
            x.free();
        }
        for p in PROGRAMS { for m in MATRICES {
            let (mut w, mut t) = (-1, -1.);
            say!(o, "{p} {m:?} {} {}", k!(s, blast_get_suggested_window_size(p, Some(m.into()), &mut w)), k!(s, blast_get_suggested_threshold(p, Some(m.into()), &mut t)));
            say!(o, "{w} {t}");
        } }
        say!(o, "{}", k!(s, blast_get_suggested_threshold(eBlastTypeBlastp, None, &mut 0.)));
    });
}
#[test]
fn error_messages() {
    both("messages", |s, o| unsafe {
        let mut m = Messages::new(s);
        type Write = unsafe extern "C-unwind" fn(*mut *mut CMessage, u32, i32, *const c_char) -> i16;
        type PerrorEx = unsafe extern "C-unwind" fn(*mut *mut CMessage, i16, *const c_char, i32, i32);
        type Perror = unsafe extern "C-unwind" fn(*mut *mut CMessage, i16, i32);
        type Post = unsafe extern "C-unwind" fn(*mut CMessage) -> i16;
        type NewOrigin = unsafe extern "C-unwind" fn(*const c_char, u32) -> *mut COrigin;
        type FreeOrigin = unsafe extern "C-unwind" fn(*mut COrigin) -> *mut COrigin;
        for i in 0..4 {
            let (context, text) = (i as i32 - 1, c"something happened");
            say!(o, "{}", if s == Side::C { c_fn!(oracle_blast_message__Blast_MessageWrite: Write)(&mut m.c, i, context, text.as_ptr()) } else { blast_message_write(Some(&mut m.rust), i, context, text) });
        }
        say!(o, "{}", if s == Side::C { c_fn!(oracle_blast_message__Blast_MessageWrite: Write)(null_mut(), 1, 0, c"x".as_ptr()) } else { blast_message_write(None, 1, 0, c"x") });
        for code in -5..260i16 {
            let file = (code % 2 != 0).then_some(c"file.c");
            if s == Side::C { c_fn!(oracle_blast_message__Blast_PerrorEx: PerrorEx)(&mut m.c, code, file.map_or(null(), |f| f.as_ptr()), 12, code as i32) } else { blast_perror_ex(&mut m.rust, code, file, 12, code as i32) }
        }
        for code in [0, 50, 75, 101, 102, 201, 202, 203, 300, 400, 401] {
            if s == Side::C { c_fn!(oracle_blast_message__Blast_Perror: Perror)(&mut m.c, code, 3) } else { blast_perror(&mut m.rust, code, 3) }
        }
        say!(o, "{}", m.text());
        say!(o, "{}", if s == Side::C { c_fn!(oracle_blast_message__Blast_MessagePost: Post)(null_mut()) } else { blast_message_post(None) });
        say!(o, "{}", if s == Side::C { c_fn!(oracle_blast_message__Blast_MessagePost: Post)(m.c) } else { blast_message_post(m.rust.first()) });
        for name in [Some(c"a.c"), None, Some(c"")] {
            let origin = if s == Side::C {
                let g = c_fn!(oracle_blast_message__SMessageOriginNew: NewOrigin)(name.map_or(null(), |f| f.as_ptr()), 44);
                let origin = g.as_ref().map(|g| (text(g.filename), g.lineno));
                assert!(c_fn!(oracle_blast_message__SMessageOriginFree: FreeOrigin)(g).is_null());
                origin
            } else { s_message_origin_new(name, 44).map(|g| (text(g.filename.as_ptr()), g.lineno)) };
            say!(o, "{origin:?}");
        }
    });
}
unsafe fn read_matrix(s: Side, sbp: *mut BlastScoreBlk, file: &std::path::Path, protein: bool) -> i16 {
    unsafe {
        if s == Side::Rust {
            let mut fp = std::io::BufReader::new(std::fs::File::open(file).unwrap());
            return if protein { blast_rs::algo::blast::core::blast_stat::blast_score_blk_protein_matrix_read(sbp, &mut fp) } else { blast_rs::algo::blast::core::blast_stat::blast_score_blk_nucleotide_matrix_read(sbp, &mut fp) };
        }
        type Read = unsafe extern "C-unwind" fn(*mut BlastScoreBlk, *mut libc::FILE) -> i16;
        let read = if protein { c_fn!(oracle_blast_stat__BlastScoreBlkProteinMatrixRead: Read) } else { c_fn!(oracle_blast_stat__BlastScoreBlkNucleotideMatrixRead: Read) };
        let fp = libc::fopen(CString::new(file.to_str().unwrap()).unwrap().as_ptr(), c"r".as_ptr());
        let status = read(sbp, fp);
        libc::fclose(fp);
        status
    }
}
/// the constant tables against the lists and arrays that C makes of its own
#[test]
fn matrix_tables() {
    use blast_rs::algo::blast::core::blast_stat::{blast_get_matrix_values, blast_load_matrix_values};
    use std::ffi::{c_int, c_void};
    #[repr(C)]
    struct Info { name: *const c_char, values: *const [f64; 11], prefs: *const i32, max_number_values: i32 }
    fn show(o: &mut String, name: &str, values: &[[f64; 11]], prefs: &[i32]) {
        say!(o, "{name} {prefs:?}");
        for v in values { say!(o, "{:?}", v.map(f64::to_bits)) }
    }
    for std in [0u8, 1] {
        both("BlastLoadMatrixValues", |s, o| {
            if s == Side::Rust {
                for m in blast_load_matrix_values(std as _) { show(o, m.name, m.values, m.prefs) }
                return;
            }
            let load = c_fn!(oracle_blast_stat__BlastLoadMatrixValues: unsafe extern "C-unwind" fn(u8) -> *mut ListNode);
            let free = c_fn!(oracle_blast_stat__BlastMatrixValuesDestruct: unsafe extern "C-unwind" fn(*mut ListNode) -> *mut ListNode);
            unsafe {
                let head = load(std);
                let mut p = head;
                while !p.is_null() {
                    let m = &*(*p).ptr.cast::<Info>();
                    let n = m.max_number_values as usize;
                    show(o, CStr::from_ptr(m.name).to_str().unwrap(), std::slice::from_raw_parts(m.values, n), std::slice::from_raw_parts(m.prefs, n));
                    p = (*p).next;
                }
                free(head);
            }
        });
    }
    both("Blast_GetMatrixValues", |s, o| {
        for name in MATRICES.map(Some).into_iter().chain([None]) {
            say!(o, "{name:?}");
            let columns = [3, 4, 5, 6, 7];
            if s == Side::Rust {
                let m = blast_get_matrix_values(name.map(|n| n.into()), 0);
                say!(o, "{}", m.map_or(0, |m| m.values.len()));
                if let Some(m) = m {
                    say!(o, "{:?} {:?} {:?}", m.values.iter().map(|v| v[0] as i32).collect::<Vec<_>>(), m.values.iter().map(|v| v[1] as i32).collect::<Vec<_>>(), m.prefs);
                    for c in columns { say!(o, "{:?}", m.values.iter().map(|v| v[c].to_bits()).collect::<Vec<_>>()) }
                }
                continue;
            }
            type Get = unsafe extern "C-unwind" fn(*const c_char, *mut *mut i32, *mut *mut i32, *mut *mut f64, *mut *mut f64, *mut *mut f64, *mut *mut f64, *mut *mut f64, *mut *mut i32) -> i16;
            let get = c_fn!(oracle_blast_stat__Blast_GetMatrixValues: Get);
            let (mut open, mut extend, mut prefs) = (null_mut(), null_mut(), null_mut());
            let mut x = [null_mut::<f64>(); 5];
            let [a, b, c, d, e] = &mut x;
            unsafe {
                let n = get(name.map_or(null(), |n| n.as_ptr()), &mut open, &mut extend, a, b, c, d, e, &mut prefs) as c_int as usize;
                say!(o, "{n}");
                if n == 0 { continue }
                let ints = |p: *mut i32| std::slice::from_raw_parts(p, n);
                say!(o, "{:?} {:?} {:?}", ints(open), ints(extend), ints(prefs));
                for p in x { say!(o, "{:?}", std::slice::from_raw_parts(p, n).iter().map(|v| v.to_bits()).collect::<Vec<_>>()) }
                for p in [open, extend, prefs] { libc::free(p.cast::<c_void>()) }
                for p in x { libc::free(p.cast::<c_void>()) }
            }
        }
    });
}
#[test]
fn matrix_reports() {
    both("allowed values", |s, o| unsafe {
        for m in MATRICES {
            say!(o, "{m:?} {}", taken(k!(s, blast_print_allowed_values(Some(m.into()), 11, 1))));
            for std in [0, 1] { say!(o, "{}", taken(k!(s, blast_print_matrix_message(Some(m.into()), std)))) }
            let mut e = Messages::new(s);
            say!(o, "{} {}", with_messages!(s, blast_stat::blast_karlin_report_allowed_values, oracle_blast_stat__BlastKarlinReportAllowedValues, (A Some(m.into()); e)), e.text());
            let (mut a, mut b) = (-1, -1);
            say!(o, "{} {a} {b}", k!(s, blast_get_protein_gap_existence_extend_params(Some(m.into()), &mut a, &mut b)));
            say!(o, "{a} {b}");
        }
        for r in -1..12 { for p in -12..2 {
            if r == 0 && p == 0 { continue }                   // division by zero in both
            say!(o, "{r} {p} {}", k!(s, blast_check_reward_penalty_scores(r, p)));
            for start in [(-1, -1), (0, 0), (5, 2), (100, 100)] { let (mut a, mut b) = start; say!(o, "{}", k!(s, blast_get_nucleotide_gap_existence_extend_params(r, p, &mut a, &mut b))); say!(o, "{a} {b}") }
        } }
    });
    both("matrix files", |s, o| unsafe {
        let dir = std::env::temp_dir().join(format!("blast-direct-{}-{s:?}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // A protein matrix as NCBI's data files have it, whole and damaged.
        let letters = "ARNDCQEGHILKMFPSTWYVBZX*";
        let mut good = String::from("# comment one\n# comment two\n   ");
        for c in letters.chars() { write!(good, "  {c}").unwrap() }
        good.push('\n');
        let mut g = Rng(4);
        for (i, c) in letters.chars().enumerate() { write!(good, "{c} ").unwrap(); for j in 0..24 { write!(good, "{:3}", if i == j { 7 } else { g.range(-5, 2) }).unwrap() } good.push('\n') }
        for (i, t) in [good.clone(), good.replace("  7", " 7.6"), good.lines().take(9).collect::<Vec<_>>().join("\n") + "\n", String::new(), good.replace("R ", "1 ")].iter().enumerate() {
            let f = dir.join(format!("m{i}"));
            std::fs::write(&f, t).unwrap();
            let sbp = k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 1));
            say!(o, "{i} {}", read_matrix(s, sbp, &f, true));
            if i < 2 { for r in 0..28 { say!(o, "{:?}", std::slice::from_raw_parts(*score_matrix(sbp).rows_ptr().add(r), 28)) } }
            say!(o, "{}", k!(s, blast_score_blk_check(sbp)));
            k!(s, blast_score_blk_free(sbp));
        }
        // And one of nucleotides, as RepeatMasker has them
        let good = "# made up\n  # FREQS A 0.285 C 0.215 G 0.215 T 0.285\n    A   R   G   C   Y   T   K   M   S   W   N   X\nA   8   0 -10 -18 -19 -21 -14  -4 -14  -5  -1 -30\nR   2   1   1 -18 -18 -19  -8  -8  -8  -8  -1 -30\nG  -6   1  10 -18 -18 -18  -4 -15  -4 -15  -1 -30\nC -18 -18 -18  10   1  -6 -15  -4  -4 -15  -1 -30\nY -19 -18 -18   1   1   2  -8  -8  -8  -8  -1 -30\nT -21 -19 -18 -10   0   8  -4 -14 -14  -5  -1 -30\nK -14  -8  -4 -14  -7  -4  -4 -14  -9  -9  -1 -30\nM  -4  -7 -14  -4  -8 -14 -14  -4  -9  -9  -1 -30\nS -12  -8  -4  -4  -8 -12  -8  -8  -4 -13  -1 -30\nW  -5  -9 -16 -16  -9  -5 -10 -10 -16  -5  -1 -30\nN  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1 -30\nX -30 -30 -30 -30 -30 -30 -30 -30 -30 -30 -30 -30\n";
        let damaged = [
            good.to_string(), good.replace("0.285 C", ""), good.replace("FREQS", "FREQ"), good.replace("FREQS A 0.285 C 0.215 G 0.215 T 0.285", "FREQS"), good.replace("0.215 G", "x G"),
            good.replace("-21 -14", "-21 z"), good.replace("-21 -14", "-21"), good.replace("Y -19", "  -19"), good.trim_end().to_string(), good.replace('#', "\x0b#").replace("-18", "-18.7"), String::new(),
            good.replace("X -30", "99999999999 -30"),
        ];
        for (i, t) in damaged.iter().enumerate() {
            let f = dir.join(format!("n{i}"));
            std::fs::write(&f, t).unwrap();
            let sbp = k!(s, blast_score_blk_new(BLASTNA_SEQ_CODE as u8, 1));
            let status = read_matrix(s, sbp, &f, false);
            say!(o, "{i} {status}");
            if status == 0 { say!(o, "{}", hex(score_matrix(sbp).lambda)); for r in 0..16 { say!(o, "{:?}", std::slice::from_raw_parts(*score_matrix(sbp).rows_ptr().add(r), 16)) } }
            if s == Side::C {
                let mut c = (&raw const (*sbp).comments).cast::<*mut ListNode>().read();
                while !c.is_null() { say!(o, "{:?}", CStr::from_ptr((*c).ptr.cast())); c = (*c).next }
            } else if let Some(comments) = &(*sbp).comments { for c in &comments[..] { say!(o, "{:?}", &**c) } }
            k!(s, blast_score_blk_free(sbp));
        }
        std::fs::remove_dir_all(&dir).unwrap();
        say!(o, "{}", k!(s, blast_score_blk_check(null_mut())));
        let sbp = k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 1));
        let mut rf = letter_freqs(28, BLASTAA_SEQ_CODE);
        say!(o, "{} {:?}", k!(s, blast_res_freq_clr(&*sbp, &mut rf)), &rf.prob0[..]);
        k!(s, blast_score_blk_free(sbp));
    });
    both("packed matrix", |s, o| unsafe {
        for n in MATRICES {
            let mut m: Box<SNCBIFullScoreMatrix> = Box::new(std::mem::zeroed());
            let found = match s {
                Side::C => {
                    let p = c_fn!(oracle_raw_scoremat__NCBISM_GetStandardMatrix: unsafe extern "C-unwind" fn(*const c_char) -> *const c_void)(n.as_ptr());
                    if !p.is_null() { c_fn!(oracle_raw_scoremat__NCBISM_Unpack: unsafe extern "C-unwind" fn(*const c_void, *mut SNCBIFullScoreMatrix))(p, &mut *m); }
                    !p.is_null()
                }
                Side::Rust => ncbism_get_standard_matrix(n).map(|p| ncbism_unpack(p, &mut m)).is_some(),
            };
            if !found { say!(o, "{n:?} none"); continue }
            for r in m.s { say!(o, "{r:?}") }
        }
    });
}
#[test]
fn best_word_size() {
    both("word sizes", |s, o| unsafe {
        for p in [0.59, 0.6, 0.65, 0.7, 0.77, 0.8, 0.85, 0.9, 0.95, 0.99, 1.] { for l in [-1, 5, 8, 16, 20, 50, 100, 1000, 20000] { say!(o, "{p} {l} {}", k!(s, blast_find_best_nucleotide_word_size(p, l))) } }
        let mut m = MatrixDataC::default();
        for w in [4, 11, 28, 6, 29, 30, 31] { for p in [0.6, 0.83, 0.97] { for l in [0, 1, 2, 9, 60, 255, 256, 9999] {
            let r = calls_fn!(s, crate::safe::find_hit_probability, oracle_blast_tune__s_FindHitProbability, (_, _, _, _))(&mut m, w, p, l);
            say!(o, "{w} {p} {l} {r} {} {}", m.matrix_dim, hex(m.hit_probability));
        } } }
        libc::free(m.power_matrix.cast()); libc::free(m.prod_matrix.cast());
    });
}
#[test]
fn words_and_sequences() {
    both("de Bruijn", |s, o| unsafe {
        for (n, k) in [(2, 4), (3, 4), (4, 4), (2, 20), (3, 5), (8, 2), (6, 4)] {
            let mut out = vec![0u8; (k as usize).pow(n as u32) + n as usize + 5];
            let mut alphabet: Vec<u8> = (b'a'..b'a' + k as u8).collect();
            let c = c_fn!(oracle_lookup_util__debruijn: unsafe extern "C-unwind" fn(i32, i32, *mut u8, *mut u8));
            match s { Side::C => c(n, k, out.as_mut_ptr(), alphabet.as_mut_ptr()), Side::Rust => debruijn(n, k, &mut out, Some(&alphabet)) }
            say!(o, "{n} {k} {}", String::from_utf8_lossy(&out));
            match s { Side::C => c(n, k, out.as_mut_ptr(), null_mut()), Side::Rust => debruijn(n, k, &mut out, None) }
            say!(o, "{out:?}");
        }
    });
    both("read filters", |s, o| unsafe {
        let mut g = Rng(2);
        for i in 0..400 {
            let n = g.range(15, 300) as usize;
            let mut q = match i % 4 { 0 => random(&mut g, n, false), 1 => vec![(i % 3) as u8; n], 2 => (0..n).map(|j| [0, 3][j % 2]).collect(), _ => { let u = random(&mut g, 5, false); (0..n).map(|j| u[j % 5]).collect() } };
            for _ in 0..(i % 30) { let at = g.below(n as u64) as usize; q[at] = 14 }
            say!(o, "{}", k!(s, s_find_dimer_entropy(q.as_mut_ptr(), n as i32)));
            for (f, e) in [(0.5, 16), (0.1, 20), (0.0, 0), (0.05, 28)] {
                let mut l = None;
                let q_opt = SReadQualityOptions { frac_ambig: f, entropy: e };
                say!(o, "{} {}", k!(s, filter_queries_for_mapping(q.as_mut_ptr(), n as i32, 7, &q_opt, &mut l)), show_loc(l.as_deref().map_or(null(), |l| l)));
                give_back(s, oracle_blast_filter__BlastSeqLocFree as _, l);
            }
        }
    });
    both("blocks without their sequences", |s, o| unsafe {
        let (blk, info) = setup_queries(s, eBlastTypeBlastn, &[vec![1; 90]]);
        let b = &mut *blk;
        let mut r = [SSeqRange { left: 0, right: 20 }, SSeqRange { left: 41, right: 90 }];
        f!(s, blast_util::blast_seq_blk_set_seq_ranges, oracle_blast_util__BlastSeqBlkSetSeqRanges, (_, _, _, _, _))(b, r.as_mut_ptr(), 2, 1, eSoftSubjMasking);
        for _ in 0..3 {
            say!(o, "{} {:?}", b.length, [b.sequence.is_null(), b.sequence_start.is_null(), b.sequence_start_nomask.is_null(), b.oof_sequence.is_null(), b.seq_ranges.is_null()]);
            say!(o, "{:?} {}", [b.sequence_allocated, b.sequence_start_allocated, b.nomask_allocated, b.oof_sequence_allocated, b.seq_ranges_allocated], b.num_seq_ranges);
            f!(s, blast_util::s_blast_sequence_blk_free_seq_ranges, oracle_blast_util__s_BlastSequenceBlkFreeSeqRanges, (_))(b);
            say!(o, "{} {} {}", b.seq_ranges.is_null(), b.seq_ranges_allocated, b.num_seq_ranges);
            f!(s, blast_util::blast_sequence_blk_clean, oracle_blast_util__BlastSequenceBlkClean, (_))(b);
        }
        free_blk(s, blk); free_info(s, info);
    });
    both("unsupported letters and copies", |s, o| unsafe {
        let mut g = Rng(3);
        let q: Vec<u8> = (0..200).map(|_| g.below(28) as u8).collect();
        let (blk, info) = setup_queries(s, eBlastTypeBlastp, &[q]);
        let mut c: *mut BLAST_SequenceBlk = null_mut();
        if s == Side::C {
            c_fn!(oracle_blast_util__BlastSequenceBlkCopy: unsafe extern "C-unwind" fn(*mut *mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk))(&mut c, blk);
        } else {
            blast_rs::algo::blast::core::blast_util::blast_sequence_blk_copy(own(&mut c), &*blk);
        }
        // a second copy goes into the same structure
        let first = c;
        if s == Side::C {
            c_fn!(oracle_blast_util__BlastSequenceBlkCopy: unsafe extern "C-unwind" fn(*mut *mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk))(&mut c, blk);
        } else {
            blast_rs::algo::blast::core::blast_util::blast_sequence_blk_copy(own(&mut c), &*blk);
        }
        say!(o, "{}", c == first);
        k!(s, blast_mask_unsupported_aa(blk, 26));
        for b in [blk, c] { say!(o, "{:?} {} {} {}", std::slice::from_raw_parts((*b).sequence, 200), (*b).length, (*b).sequence_allocated, (*b).sequence_start_allocated) }
        free_blk(s, c);
        for (i, p) in [(0, eBlastTypeBlastp)] { k!(s, blast_query_info_set_eff_search_space(&mut *info, p, i, 123456789012)); say!(o, "{} {}", k!(s, blast_query_info_get_eff_search_space(&*info, p, i)), (*info).contexts()[0].eff_searchsp) }
        free_blk(s, blk); free_info(s, info);
        for p in [eBlastTypeBlastn, eBlastTypeBlastx] {
            let i = given(k!(s, blast_query_info_new(p, 3)));
            for n in 0..=(*i).last_context() as usize { (*i).contexts_mut()[n].is_valid = (n % 4 != 0) as u8 }
            k!(s, blast_query_info_set_eff_search_space(&mut *i, p, 1, 55));
            for n in 0..3 { say!(o, "{}", k!(s, blast_query_info_get_eff_search_space(&*i, p, n))) }
            for n in 0..=(*i).last_context() as usize { say!(o, "{}", (*i).contexts()[n].eff_searchsp) }
            free_info(s, i);
        }
    });
    both("costs of gaps", |s, o| unsafe {
        for (a, b, c) in [(11, 1, 3), (0, 2, 7), (5, 0, 0)] { say!(o, "{}", k!(s, s_gap_cost(a, b, c))) }
    });
}
/// Low complexity regions of random sequences with few or many kinds of residues, and with all parameters
#[test]
fn seg() {
    both("seg", |s, o| unsafe {
        let mut g = Rng(77);
        for round in 0..3000 {
            let len = if round % 50 == 0 { g.range(1, 1500) } else { g.range(1, 200) };
            let kinds = g.range(1, 28);
            // The original reads the residue behind the end
            let mut q: Vec<u8> = (0..=len).map(|_| if g.below(4) == 0 { g.below(28) } else { g.below(kinds as u64) } as u8).collect();
            // A sentry inside is undefined in C, which reads its table at -55
            if g.below(5) == 0 { q[len as usize] = 201 }
            let mut p = if g.below(2) == 0 { seg_parameters_new_aa() } else {
                SegParameters { window: g.range(-1, 30), locut: g.unit() * 4. - 0.3, hicut: g.unit() * 4. - 0.3, period: g.range(-1, 2), hilenmin: 0, overlaps: 0, maxtrim: g.range(-1, 100), maxbogus: g.range(-1, 5) }
            };
            p.overlaps = g.below(2) as u8;
            let mut l = null_mut();
            let r = calls_fn!(s, crate::safe::seq_buffer_seg, oracle_blast_seg__SeqBufferSeg, (_, _, _, _, _))(q.as_mut_ptr(), len, g.range(0, 50), &mut p, &mut l);
            write!(o, "{round} {r} {} {} {} {} {} {}:", p.window, hex(p.locut), hex(p.hicut), p.period, p.maxtrim, p.maxbogus).unwrap();
            for r in ranges(l.as_ref()) { write!(o, " {}-{}", r.left, r.right).unwrap() }
            say!(o, "");
            give_back(s, oracle_blast_filter__BlastSeqLocFree as _, own(&mut l).take());
        }
    });
}
#[test]
fn composition_helpers() {
    both("entropies", |s, o| unsafe {
        let mut g = Rng(21);
        for round in 0..20 {
            let mut v: Vec<Vec<f64>> = (0..20).map(|_| (0..20).map(|_| if round % 2 == 0 { g.unit() / 200. } else { g.range(-4, 6) as f64 }).collect()).collect();
            let mut p: Vec<*mut f64> = v.iter_mut().map(|r| r.as_mut_ptr()).collect();
            let freq = |g: &mut Rng| { let f: Vec<f64> = (0..20).map(|_| 0.01 + g.unit()).collect(); let t: f64 = f.iter().sum(); f.iter().map(|x| x / t).collect::<Vec<_>>() };
            let (a, b) = (freq(&mut g), freq(&mut g));
            say!(o, "{}", hex(calls_fn!(s, crate::safe::matrix_entropy, oracle_composition_adjustment__Blast_MatrixEntropy, (_, _, _, _, _))(p.as_mut_ptr(), 20, a.as_ptr(), b.as_ptr(), 0.3176)));
            if round % 2 == 0 { say!(o, "{}", hex(calls_fn!(s, crate::safe::target_freq_entropy, oracle_composition_adjustment__Blast_TargetFreqEntropy, (_))(p.as_mut_ptr()))) }
            say!(o, "{}", hex(calls_fn!(s, crate::safe::avg_score, oracle_composition_adjustment__s_CalcAvgScore, (_, _, _, _))(v[0].as_mut_ptr(), 20, 1, a.as_ptr())));
            say!(o, "{} {}", calls_fn!(s, crate::safe::just_scale, oracle_compo_mode_condition__s_JustScaleOldMatrix, (_, _, _, _, _))(200, 300, a.as_ptr(), b.as_ptr(), c"BLOSUM62".as_ptr()), calls_fn!(s, crate::safe::never_adjust, oracle_compo_mode_condition__s_NeverAdjustMatrix, (_, _, _, _, _))(200, 300, a.as_ptr(), b.as_ptr(), c"BLOSUM62".as_ptr()));
            // Joint frequencies of a real matrix, contexts further and further away.
            let mut t: Vec<Vec<f64>> = (0..20).map(|_| vec![0.; 20]).collect();
            let mut tp: Vec<*mut f64> = t.iter_mut().map(|r| r.as_mut_ptr()).collect();
            let (mut ra, mut rb) = (vec![0.; 20], vec![0.; 20]);
            say!(o, "{}", calls_fn!(s, crate::safe::joint_probs, oracle_matrix_frequency_data__Blast_GetJointProbsForMatrix, (_, _, _, _))(tp.as_mut_ptr(), ra.as_mut_ptr(), rb.as_mut_ptr(), c"BLOSUM62".as_ptr()));
            let w = round as f64 / 20.;
            let mix = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(x, y)| (1. - w) * x + w * y).collect::<Vec<_>>();
            let (qa, qb) = (mix(&ra, &a), mix(&rb, &b));
            let (mut e, mut l, mut n) = (0., 0., 0);
            say!(o, "{}", calls_fn!(s, crate::safe::entropy_new_context, oracle_composition_adjustment__Blast_EntropyOldFreqNewContext, (_, _, _, _, _, _))(&mut e, &mut l, &mut n, tp.as_mut_ptr(), qa.as_ptr(), qb.as_ptr()));
            say!(o, "{} {} {n}", hex(e), hex(l));
        }
    });
    both("freeing memory", |s, o| unsafe {
        for size in [0, 8] {
            let mut p: *mut std::ffi::c_void = if size == 0 { null_mut() } else { libc::malloc(size) };
            k!(s, _sfree(&mut p));
            say!(o, "{}", p.is_null());
        }
    });
    both("alignment lists and heaps", |s, o| unsafe {
        let mut g = Rng(6);
        for n in 1..40 {
            let mut v: Vec<safe::Alignment> = (0..n).map(|_| { let mut a: safe::Alignment = std::mem::zeroed(); a.score = g.range(1, 9); a.query_start = g.range(0, 5); a.query_end = a.query_start + g.range(5, 9); a.match_start = g.range(0, 5); a.match_end = 20; a }).collect();
            if n % 2 == 0 { v.sort_by_key(|a| -a.score) }
            for i in 0..n - 1 { v[i].next = &raw mut v[i + 1] }
            say!(o, "{} {}", calls_fn!(s, crate::safe::are_sorted, oracle_redo_alignment__s_AlignmentsAreSorted, (_))(&mut v[0]), calls_fn!(s, crate::safe::list_length, oracle_redo_alignment__s_DistinctAlignmentsLength, (_))(&mut v[0]));
            let mut h: Vec<safe::HeapRecord> = (0..n + 1).map(|_| safe::HeapRecord { best_evalue: g.below(6) as f64, best_score: g.range(0, 5), subject_index: g.range(0, 99), these_alignments: null_mut() }).collect();
            for i in 1..=n as i32 { say!(o, "{}", calls_fn!(s, crate::safe::heap_is_valid, oracle_compo_heap__s_CompoHeapIsValid, (_, _, _))(h.as_mut_ptr(), i, n as i32)) }
        }
    });
    both("PSSM helpers", |s, o| unsafe {
        let mut g = Rng(8);
        for start in 0..2 {
            let mut t = _PSIAlignmentTraits::default();
            let mut st: u32 = start;
            for _ in 0..3 {
                match s {
                    Side::C => c_fn!(oracle_blast_psi_priv___handleEitherAlignedEitherX: unsafe extern "C-unwind" fn(*mut _PSIAlignmentTraits, *mut u32))(&mut t, &mut st),
                    Side::Rust => { let mut state = [_EPSIPurgeFsmState::eCounting, _EPSIPurgeFsmState::eResting][st as usize]; _handle_either_aligned_either_x(&mut t, &mut state); st = state as u32 }
                }
                say!(o, "{} {} {} {} {}", t.start, t.effective_length, t.n_x_residues, t.n_identical, st)
            }
        }
        let sbp = k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 1));
        (*sbp).name = Some(c"BLOSUM62".into());
        say!(o, "{}", k!(s, blast_score_blk_matrix_fill(sbp, None)));
        let std = calls_fn!(s, crate::safe::background, oracle_matrix_frequency_data__Blast_GetMatrixBackgroundFreq, (_))(c"BLOSUM62".as_ptr());
        let q = random(&mut g, 60, true);
        let bg: Vec<f64> = (0..28).map(|i| if std.is_null() { 0.05 } else { 0.03 + 0.001 * i as f64 }).collect();
        let r = match s {
            Side::C => {
                let r = c_fn!(oracle_blast_psi_priv___PSICalculateInformationContentFromScoreMatrix: unsafe extern "C-unwind" fn(*mut *mut i32, *const f64, *const u8, u32, u32, f64) -> *mut f64)(score_matrix(sbp).rows_ptr(), bg.as_ptr(), q.as_ptr(), 60, 28, 0.3176);
                let v = std::slice::from_raw_parts(r, 60).to_vec();
                libc::free(r.cast());
                v
            }
            Side::Rust => _psi_calculate_information_content_from_score_matrix(&(*sbp).matrix_rows(), &bg.try_into().unwrap(), &q, 0.3176),
        };
        for x in r { say!(o, "{}", hex(x)) }
        k!(s, blast_score_blk_free(sbp));
    });
}
/// Frequencies of letters for either side: the number of each
fn letter_freqs(size: usize, code: i32) -> Blast_ResFreq {
    let prob0: blast_rs::algo::blast::core::c_array::CArray<f64> = (0..size).map(|i| i as f64).collect::<Vec<_>>()[..].into();
    Blast_ResFreq { alphabet_code: code as u8, prob: prob0.as_ptr(), prob0 }
}
/// Nucleotide patterns: NCBI never allocates `dna_items`, so whole searches crash in C. With
/// the memory in place the functions themselves work.
#[test]
fn nucleotide_patterns() {
    both("patterns", |s, o| unsafe {
        let mut g = Rng(14);
        for (n, t) in [c"A-C-G-T-T-G", c"A-C-x(3)-G", c"[AC]-G-T-x-A-A-C", c"T-T-[AG]-A"].into_iter().enumerate() {
            let mut sbp = k!(s, blast_score_blk_new(BLASTNA_SEQ_CODE as u8, 1));
            (*sbp).reward = 1; (*sbp).penalty = -3;
            let mut rf = letter_freqs(16, BLASTNA_SEQ_CODE);
            rf.prob0.fill(0.0);
            k!(s, blast_res_freq_std_comp(&*sbp, &mut rf));
            say!(o, "{:?}", &rf.prob0[..]);
            let mut short = Box::new(SShortPatternItems { match_mask: 0, which_position_ptr: None, dna_items: None });
            // whichPositionPtr as s_ParsePattern leaves it: for each letter, bits of the positions it fits.
            let text = t.to_str().unwrap();
            let mut sets: Vec<u32> = vec![];
            for e in text.split('-') {
                let set = |c: char| match c { 'A' => 1, 'C' => 2, 'G' => 4, 'T' => 8, _ => 15 };
                if let Some(x) = e.strip_prefix("x(") { for _ in 0..x[..1].parse::<i32>().unwrap() { sets.push(15) } }
                else if e.starts_with('[') { sets.push(e.trim_matches(['[', ']']).chars().map(set).sum()) } else { sets.push(set(e.chars().next().unwrap())) }
            }
            let mut which = Box::new([0i32; 256]);
            for c in 0..4 { for (i, &p) in sets.iter().enumerate() { if p >> c & 1 != 0 { which[c] |= 1 << i } } }
            short.match_mask = 1 << (sets.len() - 1);
            short.which_position_ptr = Some(which);
            short.dna_items = Some(Box::new(std::mem::zeroed()));
            let mut blk: SPHIPatternSearchBlk = std::mem::zeroed();
            (blk.flag_pattern_length, blk.one_word_items, blk.min_pattern_match_length) = (eOneWord, Some(short), sets.len() as i32);
            k!(s, s_init_dna_pattern(&mut blk));
            let items = blk.one_word_items.as_ref().unwrap().dna_items.as_ref().unwrap();
            for i in 0..256 { say!(o, "{:x} {:x}", items.dn_awhich_prefix_positions[i], items.dn_awhich_suffix_positions[i]) }
            let mut total = 0;
            for _ in 0..60 {
                let len = g.range(24, 400);
                let packed: Vec<u8> = (0..len / 4 + 4).map(|_| g.below(256) as u8).collect();
                let mut hits = vec![0i32; 4000];
                for pos in [0, 1] {
                    let k = if s == Side::C {
                        c_fn!(oracle_pattern__s_FindHitsShortDNA: unsafe extern "C-unwind" fn(*mut i32, *const u8, i32, i32, *const SPHIPatternSearchBlk) -> i32)(hits.as_mut_ptr(), packed.as_ptr(), pos, len, &blk)
                    } else {
                        blast_rs::algo::blast::core::pattern::s_find_hits_short_dna(&mut hits, &packed, pos, len, blk.short_word())
                    };
                    say!(o, "{k} {:?}", &hits[..k as usize]);
                    total += k;
                }
            }
            assert!(total > 0, "{t:?}");
            let _ = n;
            sbp = k!(s, blast_score_blk_free(sbp));
            assert!(sbp.is_null());
        }
        // Several words: prefixes and suffixes of each.
        let mut long: Box<SLongPatternItems> = Box::new(std::mem::zeroed());
        long.num_words = 3;
        long.dna_items = Some(Box::new(std::mem::zeroed()));
        for w in 0..3 { long.match_mask_l[w] = 1 << (5 + w); for c in 0..256 { long.sll[w][c] = (g.next() & 0x3ff) as i32 } }
        let mut blk: SPHIPatternSearchBlk = std::mem::zeroed();
        (blk.flag_pattern_length, blk.multi_word_items) = (eMultiWord, Some(long));
        k!(s, s_init_dna_pattern(&mut blk));
        let items = blk.long_items().dna_items.as_ref().unwrap();
        for w in 0..3 { say!(o, "{:?} {:?}", items.dn_aprefix_sll[w], items.dn_asuffix_sll[w]) }
    });
}
#[test]
fn sequence_source() {
    both("wrapper", |s, o| unsafe {
        let mut g = Rng(1);
        let mut db = Db { seqs: (0..150).map(|i| random(&mut g, 20 + i, true)).collect(), protein: true, side: s, source: Source::Plain };
        let src = open(s, &mut db);
        say!(o, "{} {} {} {}", k!(s, blast_seq_src_get_num_seqs(src)), k!(s, blast_seq_src_get_num_seqs_stats(src)), k!(s, blast_seq_src_get_is_prot(src)), text(k!(s, blast_seq_src_get_name(src))));
        say!(o, "{}", k!(s, blast_seq_src_get_init_error(src)).is_none());
        k!(s, blast_seq_src_set_number_of_threads(src, 4));
        k!(s, blast_seq_src_set_number_of_threads(null_mut(), 4));
        let (mut t, mut n) = (-1, -1);
        k!(s, blast_get_subject_totals(src, &mut t, &mut n));
        say!(o, "{t} {n}");
        k!(s, blast_get_subject_totals(null(), &mut t, &mut n));
        say!(o, "{t} {n}");
        let mut a = k!(s, blast_seq_src_set_ranges_arg_new(3));
        for (b, e) in [(100, 200), (5000, 5100), (9000, 9100), (0, 10), (150, 3000), (20000, 20001)] { say!(o, "{} {} {}", k!(s, blast_seq_src_set_ranges_arg_add_range(&mut a, b, e, 50000)), a.num_ranges, a.capacity) }
        k!(s, blast_seq_src_set_ranges_arg_build(&mut a));
        say!(o, "{:?}", std::slice::from_raw_parts(a.ranges.raw(), 2 * a.num_ranges as usize));
        k!(s, blast_seq_src_set_seq_ranges(src, &mut *a));
        give_back(s, blast_oracle::generated::oracle_blast_seqsrc__BlastSeqSrcSetRangesArgFree as _, Some(a));
        let mut i = k!(s, blast_seq_src_iterator_new());
        say!(o, "{} {}", i.chunk_sz, i.itr_type);
        let mut c = 0; while k!(s, blast_seq_src_iterator_next(src, &mut *i)) != BLAST_SEQSRC_EOF { c += 1 }
        say!(o, "{c}");
        give_back(s, blast_oracle::generated::oracle_blast_seqsrc__BlastSeqSrcIteratorFree as _, Some(i));
        let copy = k!(s, blast_seq_src_copy(src));
        say!(o, "{}", copy.is_none());
        free_source(s, given(copy));
        free_source(s, src);
    });
}
#[test]
fn diagonal_tables_and_hits() {
    both("diagonals", |s, o| unsafe {
        let mut opt: BlastInitialWordOptions = std::mem::zeroed();
        opt.window_size = 40;
        let words = blast_rs::algo::blast::core::blast_parameters::BlastInitialWordParameters { options: &mut opt, x_dropoff_max: 0, cutoff_score_min: 0, cutoffs: [][..].into(), container_type: 0, nucl_score_table: [0; 256], matrix_only_scoring: 0, ungapped_extension: 0 };
        let mut e = None;
        say!(o, "{}", k!(s, blast_extend_word_new(3000, &words, &mut e)));
        let d: *mut blast_rs::algo::blast::core::blast_extend::BLAST_DiagTable = &raw mut **e.as_mut().unwrap().diag_table.as_mut().unwrap();
        for i in 0..(*d).diag_array_length as usize { (*(*d).levels().add(i)).set_last_hit(i as i32); (*(*d).levels().add(i)).set_flag((i % 2) as u32) }
        for off in [100, i32::MAX / 4 + 5] {
            (*d).offset = off;
            say!(o, "{} {}", k!(s, blast_extend_word_exit(e.as_mut().map_or(null_mut(), |e| &raw mut **e), 777)), (*d).offset);
            for i in [0, 1, 2, 777] { say!(o, "{} {}", (*(*d).levels().add(i)).last_hit(), (*(*d).levels().add(i)).flag()) }
        }
        say!(o, "{}", k!(s, blast_extend_word_exit(null_mut(), 777)));
        give_back(s, oracle_blast_extend__BlastExtendWordFree as _, e);
        let (mut a, mut b) = (Box::into_raw(k!(s, blast_init_hit_list_new())), Box::into_raw(k!(s, blast_init_hit_list_new())));
        let mut g = Rng(3);
        for _ in 0..300 { let (q, t, n) = (g.range(0, 900), g.range(0, 900), g.range(10, 90)); k!(s, blast_save_init_hsp(&mut *a, q, t, q + 3, t + 3, n, g.range(20, 60))); }
        say!(o, "{}", k!(s, blast_init_hit_list_is_sorted_by_score(&mut *a)));
        k!(s, blast_init_hit_list_sort_by_score(&raw mut *a));
        say!(o, "{}", k!(s, blast_init_hit_list_is_sorted_by_score(&mut *a)));
        k!(s, blast_init_hit_list_move(&mut *b, &mut *a));
        for i in 0..(*b).total as usize { let h = &*(*b).hsps().add(i); say!(o, "{} {} {}", h.offsets.qs_offsets.q_off, h.offsets.qs_offsets.s_off, h.ungapped().score) }
        say!(o, "{} {}", (*a).total, (*b).total);
        // `b` has hits, which the next move frees
        k!(s, blast_save_init_hsp(&mut *b, 1, 2, 3, 4, 5, 6));
        k!(s, blast_init_hit_list_reset(&mut *b));
        say!(o, "{} {} {}", (*b).total, (*b).allocated, (0..300).all(|i| (*(*b).hsps().add(i)).ungapped_data.is_none()));
        let mut c = Box::into_raw(k!(s, blast_init_hit_list_new()));
        k!(s, blast_save_init_hsp(&mut *b, 1, 2, 3, 4, 5, 6));
        k!(s, blast_init_hit_list_move(&mut *b, &mut *c));
        say!(o, "{} {} {} {}", (*b).total, (*b).allocated, (*c).allocated, (*c).init_hsp_array.is_none());
        k!(s, blast_save_init_hsp(&mut *b, 1, 2, 3, 4, 5, 6));
        f!(s, blast_extend::s_blast_init_hit_list_clean, oracle_blast_extend__s_BlastInitHitListClean, (_))(&mut *b);
        say!(o, "{}", (*b).init_hsp_array.is_none());
        give_back(s, oracle_blast_extend__BLAST_InitHitListFree as _, own(&mut c).take());
        give_back(s, oracle_blast_extend__BLAST_InitHitListFree as _, own(&mut b).take()); give_back(s, oracle_blast_extend__BLAST_InitHitListFree as _, own(&mut a).take());
    });
    both("diagonal hash of the index search", |s, o| unsafe {
        use blast_rs::algo::blast::core::index_ungapped::{FP_ENTRY_SIZE, ir_diag_hash, ir_fp_entry, ir_fp_entry_create, ir_hash_create};
        let mut h: *mut ir_diag_hash = if s == Side::C { c_fn!(oracle_index_ungapped__ir_hash_create: unsafe extern "C-unwind" fn() -> *mut ir_diag_hash)() } else { Box::into_raw(ir_hash_create()) };
        let mut g = Rng(3);
        for i in 0..30000u32 {
            let diag = (g.below(3000) * 64) as u32;
            let e = k!(s, ir_locate(h, diag, diag & 0xff));
            say!(o, "{} {}", (*e).diag_data.diag, (*e).diag_data.qend);
            (*e).diag_data.qend = i;
        }
        give_back(s, oracle_index_ungapped__ir_hash_destroy as _, own(&mut h).take());
        let mut e: *mut ir_fp_entry = if s == Side::C { c_fn!(oracle_index_ungapped__ir_fp_entry_create: unsafe extern "C-unwind" fn() -> *mut ir_fp_entry)() } else { Box::into_raw(ir_fp_entry_create()) };
        let first = (*e).entries.raw();
        say!(o, "{} {}", (*e).next.is_none(), (0..FP_ENTRY_SIZE as usize - 1).all(|i| (*first.add(i)).next == first.add(i + 1)));
        say!(o, "{}", (*first.add(FP_ENTRY_SIZE as usize - 1)).next.is_null());
        give_back(s, oracle_index_ungapped__ir_fp_entry_destroy as _, own(&mut e).take());
    });
}
unsafe fn open(s: Side, db: &mut Db) -> *mut BlastSeqSrc { unsafe { source(s, db) } }
#[test]
fn diagnostics_and_batches() {
    both("diagnostics", |s, o| unsafe {
        let mut a = k!(s, s_thread_local_data_array_new(6));
        k!(s, s_thread_local_data_array_trim(&mut a, 2));
        say!(o, "{} {}", a.num_elems, (0..6).filter(|&i| (*a.tld.raw().add(i)).is_some()).count());
        give_back(s, oracle_blast_traceback_mt_priv__SThreadLocalDataArrayFree as _, Some(a));
    });
}
/// The functions that C makes with macros.
#[test]
fn macro_made_functions() {
    both("members of the sequence source", |s, o| unsafe {
        let mut src: BlastSeqSrc = std::mem::zeroed();
        let mut n = 0x1000usize;
        // Any address will do: nothing is called.
        macro_rules! member { ($($get:ident $set:ident)*) => { $(
            n += 16;
            k!(s, $set(&mut src, std::mem::transmute(n)));
            k!(s, $set(null_mut(), std::mem::transmute(n)));
            say!(o, "{} {:x} {:x}", stringify!($get), std::mem::transmute::<_, usize>(k!(s, $get(&src))), std::mem::transmute::<_, usize>(k!(s, $get(null()))));
        )* } }
        member!(
            _blast_seq_src_impl_get_new_fn_ptr _blast_seq_src_impl_set_new_fn_ptr
            _blast_seq_src_impl_get_delete_fn_ptr _blast_seq_src_impl_set_delete_fn_ptr
            _blast_seq_src_impl_get_copy_fn_ptr _blast_seq_src_impl_set_copy_fn_ptr
            _blast_seq_src_impl_get_data_structure _blast_seq_src_impl_set_data_structure
            _blast_seq_src_impl_get_set_number_of_threads _blast_seq_src_impl_set_set_number_of_threads
            _blast_seq_src_impl_get_get_num_seqs _blast_seq_src_impl_set_get_num_seqs
            _blast_seq_src_impl_get_get_num_seqs_stats _blast_seq_src_impl_set_get_num_seqs_stats
            _blast_seq_src_impl_get_get_max_seq_len _blast_seq_src_impl_set_get_max_seq_len
            _blast_seq_src_impl_get_get_min_seq_len _blast_seq_src_impl_set_get_min_seq_len
            _blast_seq_src_impl_get_get_avg_seq_len _blast_seq_src_impl_set_get_avg_seq_len
            _blast_seq_src_impl_get_get_tot_len _blast_seq_src_impl_set_get_tot_len
            _blast_seq_src_impl_get_get_tot_len_stats _blast_seq_src_impl_set_get_tot_len_stats
            _blast_seq_src_impl_get_get_name _blast_seq_src_impl_set_get_name
            _blast_seq_src_impl_get_get_is_prot _blast_seq_src_impl_set_get_is_prot
            _blast_seq_src_impl_get_get_supports_partial_fetching _blast_seq_src_impl_set_get_supports_partial_fetching
            _blast_seq_src_impl_get_set_seq_range _blast_seq_src_impl_set_set_seq_range
            _blast_seq_src_impl_get_get_sequence _blast_seq_src_impl_set_get_sequence
            _blast_seq_src_impl_get_get_seq_len _blast_seq_src_impl_set_get_seq_len
            _blast_seq_src_impl_get_release_sequence _blast_seq_src_impl_set_release_sequence
            _blast_seq_src_impl_get_iter_next _blast_seq_src_impl_set_iter_next
            _blast_seq_src_impl_get_reset_chunk_iterator _blast_seq_src_impl_set_reset_chunk_iterator
        );
        k!(s, _blast_seq_src_impl_set_init_error_str(&mut src, Some(c"wrong".into())));
        k!(s, _blast_seq_src_impl_set_init_error_str(null_mut(), None));
        say!(o, "{:?} {}", k!(s, _blast_seq_src_impl_get_init_error_str(&src)).map(|t| t.get()), k!(s, _blast_seq_src_impl_get_init_error_str(null())).is_none());
        drop(src.init_error_str.take());
        say!(o, "{:x?}", std::mem::transmute::<BlastSeqSrc, [usize; size_of::<BlastSeqSrc>() / 8]>(src));
    });
    both("matrices", |s, o| unsafe {
        for (min, max) in [(-4, 11), (3, 2)] {
            let f = k!(s, blast_score_freq_new(min, max));
            say!(o, "{}", f.is_some());
            if let Some(f) = &f { say!(o, "{} {} {} {}", f.score_min, f.score_max, *f.sprob.offset(min as isize), f.sprob.offset(min as isize) == (&raw const f.sprob0).cast::<*mut f64>().read()) }
            give_back(s, blast_oracle::generated::oracle_blast_stat__Blast_ScoreFreqFree as _, f);
        }
    });
    both("matrix copies", |s, o| unsafe {
        fn matrix<T: Copy + Default>(nrows: i32, ncols: i32, f: impl Fn(usize) -> T) -> Nlm_DenseMatrix<T> { let mut m = Nlm_DenseMatrix::new(nrows, ncols); for (i, x) in m.data_mut().iter_mut().enumerate() { *x = f(i) } m }
        fn ptrs<T: Copy + Default>(m: &mut Nlm_DenseMatrix<T>) -> Vec<*mut T> { m.rows_mut().into_iter().map(|r| r.as_mut_ptr()).collect() }
        type F<T> = unsafe extern "C-unwind" fn(*mut *mut T, *mut *mut T, u32, u32);
        let (mut a, mut b) = (matrix(5, 7, |i| i as i32), matrix(5, 8, |_| -1));
        match s { Side::C => c_fn!(oracle_blast_psi_priv___PSICopyMatrix_int: F<i32>)(ptrs(&mut b).as_mut_ptr(), ptrs(&mut a).as_mut_ptr(), 4, 7), Side::Rust => _psi_copy_matrix_int(&mut b, &a, 4, 7) }
        say!(o, "{b:?}");
        let (mut a, mut b) = (matrix(5, 7, |i| i as f64 / 3.), matrix(5, 8, |_| -1.));
        match s { Side::C => c_fn!(oracle_blast_psi_priv___PSICopyMatrix_double: F<f64>)(ptrs(&mut b).as_mut_ptr(), ptrs(&mut a).as_mut_ptr(), 5, 6), Side::Rust => _psi_copy_matrix_double(&mut b, &a, 5, 6) }
        say!(o, "{b:?}");
    });
}
/// The statistics that NCBI tabulated for each matrix and pair of gap costs.
#[test]
fn statistics_tables() {
    both("proteins", |s, o| unsafe {
        for m in MATRICES {
            let r = match s {
                Side::C => {
                    #[repr(C)]
                    struct Ratios { data: *mut *mut f64, bit_scale_factor: i32 }
                    let p = c_fn!(oracle_matrix_freq_ratios___PSIMatrixFrequencyRatiosNew: unsafe extern "C-unwind" fn(*const std::ffi::c_char) -> *mut Ratios)(m.as_ptr());
                    let r = p.as_ref().map(|r| (r.bit_scale_factor, (0..28).flat_map(|i| std::slice::from_raw_parts(*r.data.add(i), 28).to_vec()).collect::<Vec<_>>()));
                    c_fn!(oracle_matrix_freq_ratios___PSIMatrixFrequencyRatiosFree: unsafe extern "C-unwind" fn(*mut Ratios) -> *mut Ratios)(p);
                    r
                }
                Side::Rust => _psi_matrix_frequency_ratios_new(m).map(|r| (r.bit_scale_factor, r.data.as_flattened().to_vec())),
            };
            if let Some((factor, ratios)) = r { say!(o, "{m:?} {factor}"); for r in ratios.chunks(28) { say!(o, "{:?}", r.iter().map(|&x| hex(x)).collect::<Vec<_>>()) } }
            for (open, extend) in (0..33).flat_map(|a| (0..6).map(move |b| (a, b))).chain([(32767, 32767), (-1, -1)]) {
                let (mut kbp, mut gbp, mut e): (Blast_KarlinBlk, Blast_GumbelBlk, _) = (std::mem::zeroed(), std::mem::zeroed(), Messages::new(s));
                say!(o, "{m:?} {open} {extend}: {}", with_messages!(s, blast_stat::blast_karlin_blk_gapped_calc, oracle_blast_stat__Blast_KarlinBlkGappedCalc, (A Some(&mut kbp), B open, C extend, D Some(m.into()); e)));
                say!(o, "{:?} {}", [kbp.lambda, kbp.k, kbp.log_k, kbp.h].map(hex), e.text());
                e = Messages::new(s);
                say!(o, "{}", with_messages!(s, blast_stat::blast_gumbel_blk_calc, oracle_blast_stat__Blast_GumbelBlkCalc, (A Some(&mut gbp), B open, C extend, D Some(m.into()); e)));
                say!(o, "{:?} {} {}", [gbp.lambda, gbp.c, gbp.g, gbp.a, gbp.alpha, gbp.sigma, gbp.a_un, gbp.alpha_un, gbp.b, gbp.beta, gbp.tau].map(hex), gbp.filled, e.text());
                for std in [0, 1] { say!(o, "{}", k!(s, blast_karlin_blk_gapped_load_from_tables(None, open, extend, Some(m.into()), std))) }
                let (mut a, mut b) = (0., 0.);
                // For a name it doesn't know, the C function frees pointers it never set.
                if m != c"NOSUCH" && m != c"" { k!(s, blast_get_alpha_beta(Some(m.into()), &mut a, &mut b, 1, open, extend, Some(&kbp))); }
                say!(o, "{} {}", hex(a), hex(b));
            }
        }
    });
    both("nucleotides", |s, o| unsafe {
        let mut u: Blast_KarlinBlk = std::mem::zeroed();
        (u.lambda, u.k, u.h, u.log_k) = (1.28, 0.46, 0.85, 0.46f64.ln());
        for r in 1..11 { for p in -12..0 { for open in [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 25] { for extend in [0, 1, 2, 3, 4, 5, 6, 10] {
            let (mut kbp, mut round, mut e): (Blast_KarlinBlk, u8, _) = (std::mem::zeroed(), 7, Messages::new(s));
            say!(o, "{r} {p} {open} {extend}: {}", with_messages!(s, blast_stat::blast_karlin_blk_nucl_gapped_calc, oracle_blast_stat__Blast_KarlinBlkNuclGappedCalc, (A &mut kbp, B open, C extend, D r, E p, F Some(&u), G &mut round; e)));
            say!(o, "{:?} {round} {}", [kbp.lambda, kbp.k, kbp.log_k, kbp.h].map(hex), e.text());
            let (mut a, mut b) = (0., 0.);
            say!(o, "{}", k!(s, blast_get_nucl_alpha_beta(r, p, open, extend, Some(&u), 1, &mut a, &mut b)));
            say!(o, "{} {}", hex(a), hex(b));
        } } } }
    });
    both("pattern searches", |s, o| unsafe {
        for m in MATRICES { for open in 1..22 { for extend in 1..5 {
            let mut x = Opts { lut: null_mut(), qsup: null_mut(), word: null_mut(), ext: null_mut(), hit: null_mut(), score: null_mut(), eff: null_mut(), psi: null_mut(), db: null_mut(), side: s, program: eBlastTypePhiBlastp };
            k!(s, blast_scoring_options_new(eBlastTypePhiBlastp, own(&mut x.score)));
            x.scores(false, 0, 0, Some(m), open, extend);
            let sbp = k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 2));
            say!(o, "{}", k!(s, blast_score_blk_matrix_init(eBlastTypePhiBlastp, x.score, sbp, None)));
            if m == c"NOSUCH" || m == c"" { k!(s, blast_score_blk_free(sbp)); x.free(); continue }
            let mut e = Messages::new(s);
            say!(o, "{m:?} {open} {extend} {}", with_messages!(s, blast_setup::s_phi_score_blk_fill, oracle_blast_setup__s_PHIScoreBlkFill, (A sbp, B x.score; e; C None)));
            say!(o, "{}", e.text());
            for v in [karlin(&(*sbp).kbp_std), karlin(&(*sbp).kbp_gap_std)] { for i in 0..2 { let k = *v.add(i); if k.is_null() { say!(o, "-") } else { say!(o, "{:?}", [(*k).lambda, (*k).k, (*k).h, (*k).log_k, (*k).param_c].map(hex)) } } }
            k!(s, blast_score_blk_free(sbp)); x.free();
        } } }
    });
}
/// Options set at random, sensible or not, and what the checks say.
#[test]
fn option_checks() {
    both("validation", |s, o| unsafe {
        let mut g = Rng(99);
        let mut messages_seen = std::collections::BTreeSet::new();
        for n in 0..60000 {
            let p = PROGRAMS[n % 12];
            let mut x = Opts { lut: null_mut(), qsup: null_mut(), word: null_mut(), ext: null_mut(), hit: null_mut(), score: null_mut(), eff: null_mut(), psi: null_mut(), db: null_mut(), side: s, program: p };
            k!(s, blast_init_default_options(p, own(&mut x.lut), own(&mut x.qsup), own(&mut x.word), own(&mut x.ext), own(&mut x.hit), own(&mut x.score), own(&mut x.eff), own(&mut x.psi), own(&mut x.db)));
            for _ in 0..1 + n % 3 {
                let (l, w, e, h, c) = (&mut *x.lut, &mut *x.word, &mut *x.ext, &mut *x.hit, &mut *x.score);
                let i = g.range(-3, 30);
                let f = i as f64 / 2.;
                match g.below(36) {
                    0 => l.word_size = i, 1 => l.word_size = [0, 110, 5000, 101][g.below(4) as usize], 2 => l.threshold = f, 3 => l.lut_type = g.below(12) as _,
                    4 => { l.mb_template_length = [16, 18, 21, 5, 24][g.below(5) as usize]; l.mb_template_type = g.range(-1, 4) } 5 => { l.mb_template_length = 18; l.word_size = g.range(10, 13); l.mb_template_type = 1 }
                    6 => w.window_size = i, 7 => w.x_dropoff = f, 8 => w.scan_range = i, 9 => e.gap_x_dropoff = f, 10 => e.gap_x_dropoff_final = f,
                    11 => e.e_prelim_gap_ext = g.below(5) as _, 12 => e.e_tback_ext = g.below(4) as _, 13 => e.composition_based_stats = i, 14 => e.unified_p = i,
                    15 => h.expect_value = f, 16 => h.cutoff_score = i, 17 => h.hitlist_size = i, 18 => h.percent_identity = f, 19 => h.longest_intron = i, 20 => h.do_sum_stats = g.below(2) as u8,
                    21 => c.gap_open = i, 22 => c.gap_extend = i, 23 => c.reward = i as i16, 24 => c.penalty = i as i16, 25 => (c.penalty, c.reward) = (0, 0), 26 => c.gapped_calculation = g.below(2) as u8,
                    27 => c.is_ooframe = 1, 28 => c.matrix = Some(MATRICES[g.below(12) as usize].into()), 29 => h.min_diag_separation = i, 30 => { x.culling(i); } 31 => { x.best_hit(f / 20., f / 25.); }
                    32 => l.stride = i as u32, 33 => h.query_cov_hsp_perc = f * 10., 34 => h.max_hsps_per_subject = i, _ => { x.culling(3).best_hit(0.1, 0.1); }
                }
            }
            let mut m = Messages::new(s);
            let st = with_messages!(s, blast_options::blast_validate_options, oracle_blast_options__BLAST_ValidateOptions, (A p, B &*x.ext, C &*x.score, D &*x.lut, E &*x.word, F &*x.hit; m));
            let t = m.text();
            say!(o, "{n} {p} {st} {t}");
            if !t.is_empty() { messages_seen.insert(t); }
            x.free();
        }
        assert!(messages_seen.len() > 25, "{messages_seen:?}");
    });
}
/// Patterns too long for a table of words that are extended over all their variants.
#[test]
fn karlin_blocks() {
    both("Blast_KarlinBlkCopy", |s, o| unsafe {
        let from = Blast_KarlinBlk { lambda: 0.267, k: 0.041, log_k: -3.19, h: 0.14, param_c: 0.5 };
        for (have_to, have_from) in [(true, true), (true, false), (false, true), (false, false)] {
            let mut to = Blast_KarlinBlk { lambda: 1.0, k: 2.0, log_k: 3.0, h: 4.0, param_c: 5.0 };
            let status = k!(s, blast_karlin_blk_copy(have_to.then_some(&mut to), have_from.then_some(&from)));
            say!(o, "{status} {:?}", [to.lambda, to.k, to.log_k, to.h, to.param_c]);
        }
    });
}
#[test]
fn packed_patterns() {
    both("s_PackPattern", |s, o| {
        let mut g = Rng(21);
        for n in 0..=30usize {
            for _ in 0..20 {
                let v: Vec<u8> = (0..n).map(|_| g.below(3) as u8).collect();
                let packed = if s == Side::C {
                    unsafe { c_fn!(oracle_phi_lookup__s_PackPattern: unsafe extern "C-unwind" fn(*const u8, i32) -> i32)(v.as_ptr(), n as i32) }
                } else {
                    blast_rs::algo::blast::core::phi_lookup::s_pack_pattern(&v)
                };
                say!(o, "{v:?} {packed}");
            }
        }
    });
}
#[test]
fn very_long_patterns() {
    let mut found = 0;
    for (n, pattern) in ["G-A-C-W-x(35)-H-K-L-Y-x(40)-T-D-R-C", "G-A-x(50)-C-W-H-K-L-x(31)-Y-T", "G-A-C-x(5,30)-W-H-x(10,40)-K-[LIVM]", "G-A-C-W-H-K-L-Y-T-D-R-C-x(100)-G-A-C-W-x(60)-[WF]-{P}-H-K",
        "G-A-x(3,30)-D-R-x(3,30)-W", "G-A-x(3,30)-G-A-C-W-H-K-L-Y-x(3,30)-D-R", "D-R-x(2,40)-G-A-x(5,30)-W-W-C-H-K-L-Y-x(35)-C-D", "[GA]-[AG]-x(200)-W-W-x(33)-C-x(34)-D", "G-A-x(9)-x(9)-x(9)-x(9)-x(9)-C-W-x(2,60)-H-K"].iter().enumerate() {
        let hits = std::cell::Cell::new(0);
        both(pattern, |s, o| unsafe {
            let mut g = Rng(n as u64 + 5);
            // Sequences that match: each element of the pattern written out, now and then with an error.
            let mut q = random(&mut g, 50, true);
            for _ in 0..12 {
                for e in pattern.split('-') {
                    if let Some(k) = e.strip_prefix("x(") {
                        let k: Vec<i32> = k.trim_end_matches(')').split(',').map(|v| v.parse().unwrap()).collect();
                        let k = g.range(k[0], k[k.len() - 1] + 1) as usize;
                        q.extend(random(&mut g, k, true));
                    } else {
                        let c = if e.starts_with('{') { "A" } else { &e.trim_start_matches('[')[..1] };
                        q.extend(encode(if g.below(60) == 0 { "Q" } else { c }, true));
                    }
                }
                let k = g.range(0, 60) as usize;
                q.extend(random(&mut g, k, true));
            }
            let text = CString::new(*pattern).unwrap();
            let sbp = k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 1));
            (*sbp).name = Some(c"BLOSUM62".into());
            k!(s, blast_score_blk_matrix_fill(sbp, None));
            k!(s, blast_score_blk_kbp_ideal_calc(sbp));
            let (mut e, mut blk) = (Messages::new(s), None::<Box<SPHIPatternSearchBlk>>);
            say!(o, "{}", with_messages!(s, phi_lookup::sphi_pattern_search_blk_new, oracle_phi_lookup__SPHIPatternSearchBlkNew, (A text.as_c_str().into(), B 0, C sbp, D &mut blk; e)));
            say!(o, "{} {}", blk.is_none(), e.text());
            k!(s, blast_score_blk_free(sbp));
            if let Some(blk) = blk {
                say!(o, "length {} probability {}", blk.flag_pattern_length, hex(blk.pattern_probability));
                let mut v = vec![0i32; 20000];
                for from in [0, 1, 200] {
                    let k = if s == Side::C {
                        c_fn!(oracle_pattern__FindPatternHits: unsafe extern "C-unwind" fn(*mut i32, *const u8, i32, u8, *const SPHIPatternSearchBlk) -> i32)(v.as_mut_ptr(), q.as_ptr().add(from), (q.len() - from) as i32, 0, &*blk)
                    } else {
                        blast_rs::algo::blast::core::pattern::find_pattern_hits(&mut v, &q[from..], (q.len() - from) as i32, 0, &blk)
                    };
                    say!(o, "{k} {:?}", &v[..k as usize]);
                    hits.set(hits.get() + k);
                }
                give_back(s, oracle_phi_lookup__SPHIPatternSearchBlkFree as _, Some(blk));
            }
        });
        println!("{pattern}: {}", hits.get());
        found += hits.get();
    }
    assert!(found > 50);
}

/// C keeps the word that is searched for in the pattern itself, so threads disturb each other (BLAST-B066). Only the port is tested.
#[test]
fn very_long_pattern_in_threads() {
    let s = Side::Rust;
    let mut g = Rng(77);
    let seqs: Vec<Vec<u8>> = (0..200).map(|_| {
        let mut q = random(&mut g, 40, true);
        for _ in 0..4 {
            for (word, gap) in [("GAC", (3, 31)), ("HKLY", (3, 31)), ("DRW", (0, 20))] {
                q.extend(encode(word, true));
                let k = g.range(gap.0, gap.1) as usize;
                q.extend(random(&mut g, k, true));
            }
        }
        q
    }).collect();
    unsafe {
        let sbp = k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 1));
        (*sbp).name = Some(c"BLOSUM62".into());
        k!(s, blast_score_blk_matrix_fill(sbp, None));
        k!(s, blast_score_blk_kbp_ideal_calc(sbp));
        let mut blk = None;
        assert_eq!(blast_rs::algo::blast::core::phi_lookup::sphi_pattern_search_blk_new(c"G-A-C-x(3,30)-H-K-L-Y-x(3,30)-D-R-W".into(), 0, sbp, &mut blk, None), 0);
        let blk = blk.unwrap();
        let search = |q: &Vec<u8>| {
            let mut v = vec![0i32; 20000];
            let n = blast_rs::algo::blast::core::pattern::find_pattern_hits(&mut v, q, q.len() as i32, 0, &blk);
            v.truncate(n as usize);
            v
        };
        let alone: Vec<_> = seqs.iter().map(search).collect();
        assert!(alone.iter().filter(|v| !v.is_empty()).count() > 100);
        std::thread::scope(|t| for _ in 0..8 { t.spawn(|| for _ in 0..50 { for (q, v) in seqs.iter().zip(&alone) { assert!(search(q) == *v) } }); });
        k!(s, blast_score_blk_free(sbp));
    }
}

/// Where C writes or reads outside of its arrays (BLAST-B067 to B069). Only the port is tested.
#[test]
fn patterns_that_c_cannot_take() {
    use blast_rs::algo::blast::core::pattern::find_pattern_hits;
    let s = Side::Rust;
    let sbp = unsafe { k!(s, blast_score_blk_new(BLASTAA_SEQ_CODE as u8, 1)) };
    unsafe { (*sbp).name = Some(c"BLOSUM62".into()) };
    unsafe { k!(s, blast_score_blk_matrix_fill(sbp, None)) };
    let make = |pattern: &CStr| {
        let (mut blk, mut e) = (None, vec![]);
        let status = unsafe { blast_rs::algo::blast::core::phi_lookup::sphi_pattern_search_blk_new(pattern.into(), 0, sbp, &mut blk, Some(&mut e)) };
        (status, blk.unwrap(), e.len())
    };
    for p in [c"A-x(", c"A-x(3", c"A-x(3,", c"A-x(3,5", c"A(", c"A(3", c"{A", c"{", c"[A", c"A(331)", c"A(200000)", c"A-x(400,401)-A"] {
        let (status, _, messages) = make(p);
        assert_eq!((status, messages), (-1, 1), "{p:?}");
    }
    let many = encode(&"A".repeat(35000), true);
    let mut v = vec![0i32; 20000];
    for p in [c"-", c"A(-5)"] {
        let (status, blk, _) = make(p);
        assert_eq!((status, find_pattern_hits(&mut v, &many, 35000, 0, &blk)), (0, 0), "{p:?}");
    }
    for p in [c"A-x(5)-A", c"A-x(35)-A", c"A-x(0,400)-A", c"A-x(1,9)-x(1,9)-x(1,9)-x(1,9)-x(1,9)-x(1,9)-x(1,9)-x(1,9)-A", c"\xe9-A", c"A-x(a,b)-A"] {
        let (status, blk, _) = make(p);
        assert_eq!(status, 0, "{p:?}");
        let n = find_pattern_hits(&mut v, &many, 35000, 0, &blk);
        println!("{p:?}: {n}");
        assert!(n % 2 == 0 && v[..n as usize].chunks(2).all(|h| 0 <= h[1] && h[1] <= h[0] && h[0] < 35000), "{p:?}");
    }
    unsafe { k!(s, blast_score_blk_free(sbp)) };
}

/// A new matrix: the sizes, and zeros everywhere
#[test]
fn new_score_matrix() {
    both("new score matrix", |side, o| unsafe {
        for (ncols, nrows) in [(28usize, 28usize), (16, 16), (28, 10), (28, 15), (1, 28), (300, 28)] {
            let c = c_fn!(oracle_blast_stat__SBlastScoreMatrixNew: unsafe extern "C-unwind" fn(usize, usize) -> *mut SPositionMatrix);
            let free = c_fn!(oracle_blast_stat__SBlastScoreMatrixFree: unsafe extern "C-unwind" fn(*mut SPositionMatrix) -> *mut SPositionMatrix);
            let owned = s_blast_score_matrix_new(ncols, nrows);
            let m: *const SPositionMatrix = match side { Side::C => c(ncols, nrows), Side::Rust => (&raw const *owned).cast() };
            say!(o, "{} {} {}", (*m).ncols, (*m).nrows, hex((*m).lambda));
            for i in 0..ncols {
                say!(o, "{} {:?}", hex(*(*m).freqs.as_ref().unwrap().as_ptr().add(i)), std::slice::from_raw_parts(*(*m).data.add(i), nrows));
            }
            if let Side::C = side { free(m.cast_mut()); }
        }
    });
}
