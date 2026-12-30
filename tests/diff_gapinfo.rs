//! gapinfo.c and sfree against the original, plus NCBI's gapinfo_unit_test.cpp.
mod common;
use blast_rs::algo::blast::core::{blast_util::_sfree, gapinfo::*};
use common::Rng;
use std::ffi::c_void;
use std::ptr::null_mut;

type New = unsafe extern "C-unwind" fn() -> *mut GapPrelimEditBlock;
type Add = unsafe extern "C-unwind" fn(*mut GapPrelimEditBlock, EGapAlignOpType, i32);
type Two = unsafe extern "C-unwind" fn(*mut GapPrelimEditBlock, *mut GapPrelimEditBlock);
type AddNew = unsafe extern "C-unwind" fn(*mut GapPrelimEditBlock, EGapAlignOpType, i32) -> i16;
type Realloc = unsafe extern "C-unwind" fn(*mut GapPrelimEditBlock, i32) -> i16;
type Reset = unsafe extern "C-unwind" fn(*mut GapPrelimEditBlock);
type Free = unsafe extern "C-unwind" fn(*mut GapPrelimEditBlock) -> *mut GapPrelimEditBlock;

unsafe fn prelim(b: *mut GapPrelimEditBlock) -> (i32, i32, u32, Vec<(u32, i32)>) {
    unsafe { ((*b).num_ops_allocated, (*b).num_ops, (*b).last_op, (0..(*b).num_ops as usize).map(|i| { let e = *(*b).edit_ops.add(i); (e.op_type, e.num) }).collect()) }
}
unsafe fn script(s: *mut GapEditScript) -> Option<(i32, Vec<(u32, i32)>)> {
    unsafe { (!s.is_null()).then(|| ((*s).size, (0..(*s).size as usize).map(|i| (*(*s).op_type.add(i), *(*s).num.add(i))).collect())) }
}

#[test]
fn preliminary_edit_blocks() {
    let c = (c_fn!(oracle_gapinfo__GapPrelimEditBlockNew: New), c_fn!(oracle_gapinfo__GapPrelimEditBlockAdd: Add), c_fn!(oracle_gapinfo__GapPrelimEditBlockAppend: Two),
        c_fn!(oracle_gapinfo__s_GapPrelimEditBlockAddNew: AddNew), c_fn!(oracle_gapinfo__s_GapPrelimEditBlockRealloc: Realloc),
        c_fn!(oracle_gapinfo__GapPrelimEditBlockReset: Reset), c_fn!(oracle_gapinfo__GapPrelimEditBlockFree: Free));
    let r: (New, Add, Two, AddNew, Realloc, Reset, Free) = (gap_prelim_edit_block_new, gap_prelim_edit_block_add, gap_prelim_edit_block_append,
        s_gap_prelim_edit_block_add_new, s_gap_prelim_edit_block_realloc, gap_prelim_edit_block_reset, gap_prelim_edit_block_free);
    let mut grew = false;
    for seed in 1..60 {
        let run = |f: (New, Add, Two, AddNew, Realloc, Reset, Free)| unsafe {
            let (mut g, mut log) = (Rng(seed), vec![]);
            let (a, b) = (f.0(), f.0());
            for _ in 0..400 {
                let (op, n) = (g.range(0, 7) as u32, g.range(0, 30));
                match g.below(60) {
                    0 => f.2(a, b),
                    1 => log.push((f.4(a, g.range(0, 600)) as i32, 0, 0, vec![])),
                    2 => f.5(b),
                    3..10 => log.push((f.3(b, op, n) as i32, 0, 0, vec![])),
                    10..30 => f.1(b, op, n),
                    _ => f.1(a, op, n),
                }
                log.push(prelim(a));
                log.push(prelim(b));
            }
            f.5(null_mut());
            assert!(f.6(a).is_null() && f.6(b).is_null() && f.6(null_mut()).is_null());
            log
        };
        let (x, y) = (run(c), run(r));
        grew |= x.iter().any(|l| l.0 > 200);
        assert!(x == y, "seed {seed}");
    }
    assert!(grew, "reallocation was never exercised");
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
fn state_arrays_and_sfree() {
    type Gf = unsafe extern "C-unwind" fn(*mut GapStateArrayStruct) -> *mut GapStateArrayStruct;
    type Sf = unsafe extern "C-unwind" fn(*mut *mut c_void);
    let fs: [Gf; 2] = [c_fn!(oracle_gapinfo__GapStateFree: Gf), gap_state_free];
    let ss: [Sf; 2] = [c_fn!(oracle_blast_util____sfree: Sf), _sfree];
    for k in 0..2 {
        unsafe {
            let mut head = null_mut();
            for i in 0..50 {
                let s: *mut GapStateArrayStruct = libc::calloc(1, size_of::<GapStateArrayStruct>()).cast();
                (*s).state_array = if i % 7 == 0 { null_mut() } else { libc::malloc(100).cast() };
                (*s).next = head;
                head = s;
            }
            assert!(fs[k](head).is_null() && fs[k](null_mut()).is_null());
            let mut p = libc::malloc(10);
            ss[k](&raw mut p);
            assert!(p.is_null());
            ss[k](&raw mut p);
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
