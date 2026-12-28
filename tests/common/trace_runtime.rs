//! Copied by tools/trace.py into the traced build of the port as its module `trace`.
#![allow(static_mut_refs)]
use core::ffi::c_void;

pub struct Log { pub on: bool, pub side: usize, pub events: [Vec<(u32, u64)>; 2], pub window: std::ops::Range<usize>, pub text: [Vec<String>; 2] }
pub static mut LOG: Log = Log { on: false, side: 0, events: [vec![], vec![]], window: 0..0, text: [vec![], vec![]] };

/// malloc with defined contents, so unset fields compare equal.
pub unsafe fn malloc(n: usize) -> *mut c_void { unsafe { libc::calloc(1, n) } }

pub unsafe fn record(id: u32, phase: u32, v: &[u64], p: &[(u32, *const c_void)]) {
    unsafe {
        let l = &mut LOG;
        if !l.on { return }
        let (mut h, i) = (0xcbf29ce484222325u64, l.events[l.side].len());
        let show = l.window.contains(&i);
        let mut t = String::new();
        let mut put = |n: &str, x: u64| {
            h = (h ^ x).wrapping_mul(0x100000001b3).rotate_left(23);
            if show { t += &if x >> 52 != 0 && x >> 40 != 0xffffff { format!(" {n}={:e}/{x:x}", f64::from_bits(x)) } else { format!(" {n}={}", x as i64) } }
        };
        for &x in v { put("", x) }
        for &(ty, q) in p { if !q.is_null() { dump(ty, q, &mut put) } }
        l.events[l.side].push((id << 1 | phase, h));
        if show { l.text[l.side].push(format!("{i} {} {}:{t}", if phase == 0 { "->" } else { "<-" }, NAMES[id as usize])) }
    }
}
/// Called by the Rust side.
pub unsafe fn event(_side: usize, id: u32, phase: u32, v: &[u64], p: &[(u32, *const c_void)]) { unsafe { record(id, phase, v, p) } }
/// Called by the C side.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn trace_event(id: u32, phase: i32, v: *const u64, n: i32, t: *const u32, p: *const *const c_void, np: i32) {
    unsafe {
        if !LOG.on { return }
        let ps: Vec<_> = (0..np as usize).map(|i| (*t.add(i), *p.add(i))).collect();
        record(id, phase as u32, core::slice::from_raw_parts(v, n as usize), &ps)
    }
}
