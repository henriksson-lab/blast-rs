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

unsafe fn script(s: *mut GapEditScript) -> Option<(i32, Vec<(u32, i32)>)> {
    unsafe { (!s.is_null()).then(|| ((*s).size, (0..(*s).size as usize).map(|i| (*(*s).op_type.add(i), *(*s).num.add(i))).collect())) }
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

#[test]
fn edit_scripts() {
    type Sn = unsafe extern "C-unwind" fn(i32) -> *mut GapEditScript;
    type Sd = unsafe extern "C-unwind" fn(*const GapEditScript) -> *mut GapEditScript;
    type Sx = unsafe extern "C-unwind" fn(*mut GapEditScript) -> *mut GapEditScript;
    type Sp = unsafe extern "C-unwind" fn(*mut GapEditScript, i32, *const GapEditScript, i32, i32) -> i16;
    let c = (c_fn!(oracle_gapinfo__GapEditScriptNew: Sn), c_fn!(oracle_gapinfo__GapEditScriptDup: Sd), c_fn!(oracle_gapinfo__GapEditScriptDelete: Sx), c_fn!(oracle_gapinfo__GapEditScriptPartialCopy: Sp));
    let r: (Sn, Sd, Sx, Sp) = (gap_edit_script_new, gap_edit_script_dup, gap_edit_script_delete, gap_edit_script_partial_copy);
    for seed in 1..3000 {
        let run = |f: (Sn, Sd, Sx, Sp)| unsafe {
            let mut g = Rng(seed);
            let n = g.range(-1, 40);
            let a = f.0(n);
            let mut log = vec![(0, script(a))];
            for i in 0..n.max(0) as usize {
                *(*a).op_type.add(i) = g.range(0, 8) as u32;
                *(*a).num.add(i) = g.range(1, 500);
            }
            let d = f.1(a);
            log.push((0, script(d)));
            let e = f.0(g.range(1, 40));
            let start = g.range(0, n.max(1) - 1);
            let stop = g.range(start - 1, n.max(1) - 1);
            let room = (*e).size - (stop - start + 1);
            let st = f.3(e, if room > 0 { g.range(0, room) } else { 0 }, a, start, stop);
            log.push((st, script(e)));
            assert_eq!(f.3(null_mut(), 0, a, 0, 0), -1);
            for s in [a, d, e] {
                assert!(f.2(s).is_null());
            }
            log
        };
        assert_eq!(run(c), run(r), "seed {seed}");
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
    unsafe {
        let esp = gap_edit_script_new(3);
        assert_eq!(3, (*esp).size);
        gap_edit_script_delete(esp);
        assert!(gap_edit_script_new(-1).is_null());
    }
}

/// gapinfo_unit_test.cpp, testGapEditScriptDup
#[test]
fn ncbi_gap_edit_script_dup() {
    let (nums, ops) = ([7, 11, 13], [eGapAlignSub, eGapAlignDel, eGapAlignIns]);
    unsafe {
        let esp = gap_edit_script_new(3);
        for i in 0..3 {
            *(*esp).num.add(i) = nums[i];
            *(*esp).op_type.add(i) = ops[i];
        }
        let dup = gap_edit_script_dup(esp);
        assert_eq!(3, (*dup).size);
        for i in 0..3 {
            assert_eq!((nums[i], ops[i]), (*(*dup).num.add(i), *(*dup).op_type.add(i)));
        }
        gap_edit_script_delete(esp);
        gap_edit_script_delete(dup);
    }
}
