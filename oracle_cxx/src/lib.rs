//! Entry points of NCBI's C++ toolkit (shim.cpp).
use std::ffi::c_char;

unsafe extern "C" {
    pub fn cxx_double_to_string_posix(v: f64, precision: u32, buf: *mut c_char, size: usize) -> usize;
    pub fn cxx_string_to_double_posix(s: *const c_char, used: *mut usize, finite: i32) -> f64;
    pub fn cxx_seq_id(s: *const u8, len: usize, flags: i32, many: i32, n: *mut usize) -> *const u8;
    pub fn cxx_identify_accession(s: *const u8, len: usize, flags: i32) -> u32;
    pub fn cxx_seq_id_compare(a: *const u8, na: usize, b: *const u8, nb: usize, flags: i32) -> i32;
    pub fn cxx_string_to_int(which: i32, s: *const u8, len: usize, flags: i32, base: i32, v: *mut i64) -> i32;
    pub fn cxx_matches_mask(s: *const c_char, mask: *const c_char, nocase: i32) -> i32;
    pub fn cxx_simplify(s: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_read_list(fname: *const c_char, r#type: i32, n: *mut usize) -> *const u8;
    pub fn cxx_isam_new(db: *const c_char, mol: u8, ext: u8, r#type: i32) -> *mut std::ffi::c_void;
    pub fn cxx_isam_bounds(isam: *mut std::ffi::c_void, numeric: i32, n: *mut usize) -> *const u8;
    pub fn cxx_isam_string(isam: *mut std::ffi::c_void, s: *const u8, len: usize, adjusted: i32, version_check: i32, n: *mut usize) -> *const u8;
    pub fn cxx_isam_hash(isam: *mut std::ffi::c_void, hash: u32, n: *mut usize) -> *const u8;
    pub fn cxx_isam_id(isam: *mut std::ffi::c_void, id: i64) -> i32;
    pub fn cxx_isam_list(isam: *mut std::ffi::c_void, ids: *const i64, nids: usize, text: *const u8, len: usize, as_ti: i32, negative: i32, start: i32, end: i32, n: *mut usize) -> *const u8;
    pub fn cxx_last_result(n: *mut usize) -> *const u8;
    pub fn cxx_printable_string(s: *const u8, len: usize, mode: i32, n: *mut usize) -> *const u8;
    pub fn cxx_seqdb(name: *const c_char, seqtype: i32, list_file: *const c_char, list_type: i32, list_kind: i32, begin: i32, end: i32, ids: *const c_char, what: i32, n: *mut usize) -> *const u8;
    pub fn cxx_get_self() -> u32;
    pub fn cxx_sequtil(op: i32, s: *const u8, len: usize, from: i32, to: i32, pos: u32, length: u32, n: *mut usize) -> *const u8;
    pub fn cxx_seqport(op: i32, s: *const u8, len: usize, from: i32, to: i32, pos: u32, length: u32, n: *mut usize) -> *const u8;
    pub fn cxx_options(script: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_setup(spec: *const c_char, asn: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_setup_om(spec: *const c_char, asn: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_seq_loc(asn: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_objmgr(spec: *const c_char, set: *const u8, set_len: usize, loc: *const u8, loc_len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_alnmgr(spec: *const c_char, set: *const u8, set_len: usize, alns: *const u8, alns_len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_loader(db: *const c_char, seqtype: i32, by_handle: i32, id: *const c_char, spec: *const c_char, n: *mut usize) -> *const u8;
    pub fn cxx_search(spec: *const c_char, queries: *const u8, queries_len: usize, subjects: *const u8, subjects_len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_kmer(spec: *const c_char, data: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_fasta(spec: *const c_char, data: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_msa(spec: *const c_char, data: *const u8, len: usize, n: *mut usize) -> *const u8;
    pub fn cxx_random(seed: u32, range: u32, n: *mut usize) -> *const u8;
    pub fn cxx_option_names(n: *mut usize) -> *const u8;
    pub fn cxx_code_tables(n: *mut usize) -> *const u8;
    pub fn cxx_asn_convert(r#type: *const c_char, data: *const c_char, len: usize, from_text: i32, to_text: i32, n: *mut usize) -> *const u8;
}

/// Copies the text that `f` returns with its length.
pub fn text(f: impl FnOnce(*mut usize) -> *const u8) -> Vec<u8> {
    let mut n = 0;
    let p = f(&mut n);
    unsafe { std::slice::from_raw_parts(p, n).to_vec() }
}

/// Random numbers, the same in each run.
pub struct Rng(pub u64);

impl Rng {
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn below(&mut self, n: usize) -> usize {
        ((self.next() >> 11) % n as u64) as usize
    }
    pub fn pick<'a, T>(&mut self, s: &'a [T]) -> &'a T {
        &s[self.below(s.len())]
    }
    /// `n` characters of `set`
    pub fn string(&mut self, set: &[u8], n: usize) -> Vec<u8> {
        (0..n).map(|_| *self.pick(set)).collect()
    }
}

/// Runs a test in eight threads, each with its own random numbers. SEED=1 to 8 runs only one of them.
pub fn in_parallel(f: impl Fn(Rng) + Sync) {
    let f = &f;
    let only: Option<u64> = std::env::var("SEED").ok().map(|x| x.parse().unwrap());
    std::thread::scope(|s| {
        for i in (1..=8u64).filter(|i| only.is_none_or(|o| o == *i)) {
            s.spawn(move || f(Rng(i.wrapping_mul(0x9e37_79b9_7f4a_7c15))));
        }
    });
}
