//! Every struct, constant and table of the port must match the original C exactly.
use std::collections::BTreeMap;
use std::ffi::{CStr, c_char, c_void};

/// (what, item, field) -> facts
type Report = BTreeMap<(char, String, String), (usize, usize, Vec<u8>)>;

fn kind(t: &str) -> u8 {
    match t {
        "i8" => b'b', "u8" => b'B', "i16" => b'h', "u16" => b'H', "i32" => b'i', "u32" => b'I',
        "i64" => b'q', "u64" => b'Q', "f32" => b'f', "f64" => b'd', "usize" => b'Q', _ => b'o',
    }
}
fn kind_of<T, F>(_: fn(*const T) -> *const F) -> u8 { kind(std::any::type_name::<F>()) }
fn size_of_field<T, F>(_: fn(*const T) -> *const F) -> usize { size_of::<F>() }
trait Num { fn put(self) -> (&'static str, Vec<u8>); }
macro_rules! ints { ($($t:ty)*) => { $(impl Num for $t { fn put(self) -> (&'static str, Vec<u8>) { ("i", (self as i64).to_ne_bytes().to_vec()) } })* } }
ints!(i8 u8 i16 u16 i32 u32 i64 u64 usize);
impl Num for f64 { fn put(self) -> (&'static str, Vec<u8>) { ("f", self.to_ne_bytes().to_vec()) } }
trait Str { fn get(self) -> Vec<u8>; }
impl Str for &[u8] { fn get(self) -> Vec<u8> { self.to_vec() } }
impl Str for &CStr { fn get(self) -> Vec<u8> { self.to_bytes().to_vec() } }
impl Str for *const c_char { fn get(self) -> Vec<u8> { unsafe { CStr::from_ptr(self) }.to_bytes().to_vec() } }
fn bytes<T>(p: *const T) -> Vec<u8> { unsafe { std::slice::from_raw_parts(p.cast::<u8>(), size_of::<T>()) }.to_vec() }
fn put(out: &mut Report, k: (char, &str, &str), v: (usize, usize, Vec<u8>)) {
    assert!(out.insert((k.0, k.1.into(), k.2.into()), v).is_none(), "duplicate {k:?}");
}

macro_rules! rec { ($o:ident, $n:literal, $t:ty) => { put($o, ('R', $n, ""), (size_of::<$t>(), align_of::<$t>(), vec![])) } }
macro_rules! fld { ($o:ident, $n:literal, $f:literal, $t:ty, $i:ident) => {{
    let a = |p: *const $t| unsafe { &raw const (*p).$i };
    put($o, ('F', $n, $f), (std::mem::offset_of!($t, $i), size_of_field::<$t, _>(a), vec![kind_of::<$t, _>(a)]))
}} }
macro_rules! bits { ($o:ident, $n:literal, $f:literal, $t:ty, $set:ident, $get:ident) => {{
    let mut b = vec![];
    for v in [-1i32, 1] {
        let mut t: $t = unsafe { std::mem::zeroed() };
        t.$set(v as _);
        b.extend(bytes(&t));
    }
    let mut t: $t = unsafe { std::mem::zeroed() };
    unsafe { std::ptr::write_bytes(&mut t, 0xff, 1) };
    b.extend((t.$get() as i64).to_ne_bytes());
    put($o, ('B', $n, $f), (0, 0, b))
}} }
macro_rules! konst { ($o:ident, $n:literal, $e:expr) => {{ let (k, b) = Num::put($e); put($o, ('K', $n, k), (0, 0, b)) }} }
macro_rules! string { ($o:ident, $n:literal, $e:expr) => { put($o, ('S', $n, ""), (0, 0, Str::get($e))) } }
macro_rules! table { ($o:ident, $n:literal, $e:expr) => { put($o, ('T', $n, ""), (0, 0, bytes(&raw const $e))) } }
macro_rules! ptrtab { ($o:ident, $n:literal, $e:expr, $l:expr) => {
    put($o, ('T', $n, ""), (0, 0, unsafe { std::slice::from_raw_parts($e.as_ptr().cast::<u8>(), $l) }.to_vec()))
} }

include!("generated/report.rs");

extern "C" fn sink(ctx: *mut c_void, what: c_char, item: *const c_char, field: *const c_char, a: usize, b: usize, data: *const u8, len: usize) {
    let s = |p| unsafe { CStr::from_ptr(p) }.to_str().unwrap().to_string();
    let mut d = if data.is_null() { vec![] } else { unsafe { std::slice::from_raw_parts(data, len) }.to_vec() };
    let what = what as u8 as char;
    if what == 'F' && d == [b'c'] {
        d = vec![kind(std::any::type_name::<c_char>())];
    }
    let old = unsafe { &mut *ctx.cast::<Report>() }.insert((what, s(item), s(field)), (a, b, d));
    assert!(old.is_none(), "C reported {} {} twice", s(item), s(field));
}

#[test]
fn declarations_match_c() {
    let (mut rust, mut c) = (Report::new(), Report::new());
    report(&mut rust);
    for f in blast_oracle::generated::REPORTS {
        unsafe { f(sink, (&raw mut c).cast()) };
    }
    let mut n = BTreeMap::new();
    for k in c.keys() {
        *n.entry(k.0).or_insert(0) += 1;
    }
    println!("compared {n:?} (R records, F fields, B bitfields, K numbers, S strings, T tables)");
    let mut bad = vec![];
    for k in c.keys().chain(rust.keys()).collect::<std::collections::BTreeSet<_>>() {
        if c.get(k) != rust.get(k) {
            let cut = |v: Option<&(usize, usize, Vec<u8>)>| v.map(|(a, b, d)| (*a, *b, d.len(), d.iter().take(24).copied().collect::<Vec<_>>()));
            bad.push(format!("{k:?}\n    C    {:?}\n    Rust {:?}", cut(c.get(k)), cut(rust.get(k))));
        }
    }
    assert!(bad.is_empty(), "{} mismatches:\n{}", bad.len(), bad.join("\n"));
    assert!(c.len() > 1000);
}
