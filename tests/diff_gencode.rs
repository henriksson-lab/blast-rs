//! The table of genetic codes is one for the whole process, and this test takes it down: not in one program with the
//! tests that use it.
#[macro_use]
mod common;
use blast_rs::algo::blast::core::gencode_singleton::*;
use std::fmt::Write;

macro_rules! say { ($o:expr, $($t:tt)*) => { writeln!($o, $($t)*).unwrap() } }

#[test]
fn genetic_code_singleton() {
    let code: [u8; 64] = std::array::from_fn(|i| i as u8);
    let c = || unsafe {
        let mut o = String::new();
        let fini = c_fn!(oracle_gencode_singleton__GenCodeSingletonFini: unsafe extern "C-unwind" fn());
        let add = c_fn!(oracle_gencode_singleton__GenCodeSingletonAdd: unsafe extern "C-unwind" fn(u32, *const u8) -> i16);
        let find = c_fn!(oracle_gencode_singleton__GenCodeSingletonFind: unsafe extern "C-unwind" fn(u32) -> *const u8);
        fini();
        c_fn!(oracle_gencode_singleton__GenCodeSingletonInit: unsafe extern "C-unwind" fn())();
        say!(o, "{} {} {}", add(1, code.as_ptr()), add(1, code.as_ptr()), add(3, std::ptr::null()));
        for id in [1, 2, 3] { let p = find(id); say!(o, "{}", if p.is_null() { -1 } else { *p.add(63) as i32 }) }
        fini();
        o
    };
    let r = || {
        let mut o = String::new();
        gen_code_singleton_fini();
        gen_code_singleton_init();
        say!(o, "{} {} {}", gen_code_singleton_add(1, Some(&code)), gen_code_singleton_add(1, Some(&code)), gen_code_singleton_add(3, None));
        for id in [1, 2, 3] { say!(o, "{}", gen_code_singleton_find(id).map_or(-1, |p| p[63] as i32)) }
        gen_code_singleton_fini();
        o
    };
    let (c, r) = common::traced("singleton", c, r);
    assert_eq!(c, r);
    assert_eq!(c.lines().count(), 4);
}
