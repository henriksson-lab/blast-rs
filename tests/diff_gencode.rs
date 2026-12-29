//! The table of genetic codes is one for the whole process, and this test takes it down: not in one program with the
//! tests that use it.
#[macro_use]
mod common;
use common::search::*;
use std::fmt::Write;

macro_rules! say { ($o:expr, $($t:tt)*) => { writeln!($o, $($t)*).unwrap() } }

#[test]
fn genetic_code_singleton() {
    let run = |s: Side| unsafe {
        let mut o = String::new();
        k!(s, gen_code_singleton_fini());
        k!(s, gen_code_singleton_init());
        let code: Vec<u8> = (0..64).collect();
        say!(o, "{} {}", k!(s, gen_code_singleton_add(1, code.as_ptr())), k!(s, gen_code_singleton_add(1, code.as_ptr())));
        for id in [1, 2] { let p = k!(s, gen_code_singleton_find(id)); say!(o, "{}", if p.is_null() { -1 } else { *p.add(63) as i32 }) }
        k!(s, gen_code_singleton_fini());
        o
    };
    let (c, r) = common::traced("singleton", || run(Side::C), || run(Side::Rust));
    assert_eq!(c, r);
    assert_eq!(c.lines().count(), 3);
}
