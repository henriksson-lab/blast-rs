//! gapinfo.c and sfree against the original, plus NCBI's gapinfo_unit_test.cpp.
mod common;
use blast_rs::algo::blast::core::{blast_gapalign::{s_gap_get_state, s_gap_purge_state}, blast_util::_sfree, gapinfo::*};
use common::{Rng, gaps::{self, Add, Block, Free, New, State}};
use std::ffi::c_void;
use std::ptr::null_mut;

type Two = unsafe extern "C-unwind" fn(*mut Block, *mut Block);
type AddNew = unsafe extern "C-unwind" fn(*mut Block, EGapAlignOpType, i32) -> i16;
type Realloc = unsafe extern "C-unwind" fn(*mut Block, i32) -> i16;
type Reset = unsafe extern "C-unwind" fn(*mut Block);

fn script(s: &mut Option<Box<GapEditScript>>) -> Option<(i32, Vec<(u32, i32)>)> {
    s.as_mut().map(|s| {
        let size = s.size();
        let (ops, nums) = gaps::script_arrays(s);
        (size, ops.iter().copied().zip(nums.iter().copied()).collect())
    })
}

/// The port has a Vec, so the original's allocation of more operations is only run, not compared.
#[test]
fn preliminary_edit_blocks() {
    let (new, add, append) = (c_fn!(oracle_gapinfo__GapPrelimEditBlockNew: New), c_fn!(oracle_gapinfo__GapPrelimEditBlockAdd: Add), c_fn!(oracle_gapinfo__GapPrelimEditBlockAppend: Two));
    let (add_new, realloc) = (c_fn!(oracle_gapinfo__s_GapPrelimEditBlockAddNew: AddNew), c_fn!(oracle_gapinfo__s_GapPrelimEditBlockRealloc: Realloc));
    let (reset, free) = (c_fn!(oracle_gapinfo__GapPrelimEditBlockReset: Reset), c_fn!(oracle_gapinfo__GapPrelimEditBlockFree: Free));
    let mut longest = 0;
    for seed in 1..60 {
        let mut g = Rng(seed);
        let c = unsafe { [new(), new()] };
        let mut r = [GapPrelimEditBlock::default(), GapPrelimEditBlock::default()];
        for step in 0..400 {
            let (op, n) = (g.range(0, 7) as u32, g.range(0, 30));
            unsafe {
                match g.below(60) {
                    0 => { append(c[0], c[1]); let [a, b] = &mut r; gap_prelim_edit_block_append(a, b) }
                    1 => assert_eq!(realloc(c[0], g.range(0, 600)), 0),
                    2 => { reset(c[1]); gap_prelim_edit_block_reset(&mut r[1]) }
                    3..10 if (*c[1]).last_op != op && n > 0 => { assert_eq!(add_new(c[1], op, n), 0); gap_prelim_edit_block_add(&mut r[1], op, n) }
                    3..30 => { add(c[1], op, n); gap_prelim_edit_block_add(&mut r[1], op, n) }
                    _ => { add(c[0], op, n); gap_prelim_edit_block_add(&mut r[0], op, n) }
                }
                for i in 0..2 { assert_eq!((gaps::block(c[i]), (*c[i]).last_op), (gaps::ops(&r[i].edit_ops), r[i].last_op), "seed {seed}, step {step}") }
            }
            longest = longest.max(r[0].edit_ops.len());
        }
        for b in c { assert!(unsafe { free(b) }.is_null()) }
    }
    assert!(longest > 200, "reallocation was never exercised");
}

/// Which array of the traceback each request gets, how long it is and how much of it is in use.
#[test]
fn traceback_states() {
    type Get = unsafe extern "C-unwind" fn(*mut *mut State, i32) -> *mut State;
    type Purge = unsafe extern "C-unwind" fn(*mut State) -> u8;
    type Gf = unsafe extern "C-unwind" fn(*mut State) -> *mut State;
    let (get, purge, free) = (c_fn!(oracle_blast_gapalign__s_GapGetState: Get), c_fn!(oracle_blast_gapalign__s_GapPurgeState: Purge), c_fn!(oracle_gapinfo__GapStateFree: Gf));
    let (mut most, mut replaced) = (0, 0);
    for seed in 1..60 {
        let mut g = Rng(seed);
        let (mut c, mut r) = (null_mut(), Vec::new());
        for step in 0..60 {
            if g.below(12) == 0 { unsafe { purge(c) }; s_gap_purge_state(&mut r) }
            let length = if g.below(4) == 0 { g.range(1_000_000, 5_000_000) } else { g.range(1, 900_000) };
            let use_ = g.range(1, length);
            let lengths: Vec<usize> = r.iter().map(|s| s.state_array.len()).collect();
            unsafe { (*get(&mut c, length)).used += use_ }
            s_gap_get_state(&mut r, length).used += use_;
            let mut all = vec![];
            let mut s = c;
            while !s.is_null() { unsafe { all.push(((*s).length as usize, (*s).used)); s = (*s).next } }
            assert_eq!(all, r.iter().map(|s| (s.state_array.len(), s.used)).collect::<Vec<_>>(), "seed {seed}, step {step}");
            most = most.max(r.len());
            replaced += lengths.iter().zip(&r).filter(|(a, b)| **a != b.state_array.len()).count();
        }
        assert!(unsafe { free(c) }.is_null());
    }
    assert!(most > 5 && replaced > 5, "{most} arrays, {replaced} replaced");
}

/// An edit script is the same in memory for both except for the lengths in front of the port's arrays.
#[test]
fn edit_scripts() {
    type Script = Option<Box<GapEditScript>>;
    type Sn = unsafe extern "C-unwind" fn(i32) -> Script;
    type Sd = unsafe extern "C-unwind" fn(Option<&GapEditScript>) -> Script;
    type Sx = unsafe extern "C-unwind" fn(Script) -> *mut c_void;
    type Sp = unsafe extern "C-unwind" fn(Option<&mut GapEditScript>, i32, Option<&GapEditScript>, i32, i32) -> i16;
    let (new, dup, delete, copy) = (c_fn!(oracle_gapinfo__GapEditScriptNew: Sn), c_fn!(oracle_gapinfo__GapEditScriptDup: Sd), c_fn!(oracle_gapinfo__GapEditScriptDelete: Sx), c_fn!(oracle_gapinfo__GapEditScriptPartialCopy: Sp));
    for seed in 1..3000 {
        let run = |c: bool| unsafe {
            let mut g = Rng(seed);
            let n = g.range(-1, 40);
            let mut a = if c { new(n) } else { gap_edit_script_new(n) };
            let mut log = vec![(0, script(&mut a))];
            if let Some(a) = &mut a {
                let (op_type, num) = gaps::script_arrays(a);
                for i in 0..n as usize { op_type[i] = g.range(0, 8) as u32; num[i] = g.range(1, 500) }
            }
            let mut d = if c { dup(a.as_deref()) } else { gap_edit_script_dup(a.as_deref()) };
            log.push((0, script(&mut d)));
            let size = g.range(1, 40);
            let mut e = if c { new(size) } else { gap_edit_script_new(size) };
            let start = g.range(0, n.max(1) - 1);
            let stop = g.range(start - 1, n.max(1) - 1);
            let room = size - (stop - start + 1);
            let at = if room > 0 { g.range(0, room) } else { 0 };
            let st = match (&a, &mut e) {
                (Some(a), Some(e)) if !c => gap_edit_script_partial_copy(e, at, a, start, stop),
                (None, _) if !c => -1,
                _ => copy(e.as_deref_mut(), at, a.as_deref(), start, stop),
            };
            log.push((st, script(&mut e)));
            if c {
                assert_eq!(copy(None, 0, a.as_deref(), 0, 0), -1);
                for s in [a, d, e] { assert!(delete(s).is_null()) }
            }
            log
        };
        assert_eq!(run(true), run(false), "seed {seed}");
    }
}

/// What the original does with the arrays where it uses them
#[test]
fn changes_of_edit_scripts() {
    for seed in 1..300 {
        let mut g = Rng(seed);
        let mut e = gap_edit_script_new(1).unwrap();
        let mut v = vec![(0, 0)];
        for _ in 0..60 {
            let (op, n) = (g.range(0, 3) as u32, g.range(1, 9));
            match g.below(6) {
                0 => { let k = g.range(0, e.size()); e.truncate(k); v.truncate(k as usize) }
                1 => { let k = g.range(0, e.size()); e.remove_first(k); v.drain(..k as usize); }
                2 => { e.push(op, n); v.push((op, n)) }
                _ => { e.add(op, n); match v.last_mut() { Some(l) if l.0 == op => l.1 += n, _ => v.push((op, n)) } }
            }
            assert_eq!(script(&mut Some(e.clone())).unwrap(), (v.len() as i32, v.clone()), "seed {seed}");
        }
    }
}

#[test]
fn sfree() {
    type Sf = unsafe extern "C-unwind" fn(*mut *mut c_void);
    for f in [c_fn!(oracle_blast_util____sfree: Sf), _sfree] {
        unsafe {
            let mut p = libc::malloc(10);
            f(&raw mut p);
            assert!(p.is_null());
            f(&raw mut p);
        }
    }
}

/// gapinfo_unit_test.cpp, testGapEditScriptNew
#[test]
fn ncbi_gap_edit_script_new() {
    assert_eq!(3, gap_edit_script_new(3).unwrap().size());
    assert!(gap_edit_script_new(-1).is_none());
}

/// gapinfo_unit_test.cpp, testGapEditScriptDup
#[test]
fn ncbi_gap_edit_script_dup() {
    let (nums, ops) = ([7, 11, 13], [eGapAlignSub, eGapAlignDel, eGapAlignIns]);
    let mut esp = gap_edit_script_new(3).unwrap();
    esp.arrays().0.copy_from_slice(&ops);
    esp.arrays().1.copy_from_slice(&nums);
    let dup = esp.clone();
    drop(esp);
    assert_eq!((3, &nums[..], &ops[..]), (dup.size(), dup.num(), dup.op_type()));
}
