//! Runs a complete search, database scan to traceback, on the C or the Rust core and
//! writes everything that comes out as text, floating point numbers as their bits.
#![allow(dead_code)]
use blast_rs::algo::blast::core::blast_hspstream::BlastHSPStream;
use super::hits::{CStream, Stream, free_results};
use blast_rs::algo::blast::core::c_array::CArray;
use super::messages::{CDiagnostics, FreeDiagnostics, Messages, NewDiagnostics};
use blast_rs::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPWriter};
use blast_rs::algo::blast::core::blast_diagnostics::BlastDiagnostics;
use blast_rs::algo::blast::core::blast_parameters::BlastEffectiveLengthsParameters;
use std::sync::{Arc, Mutex};
use super::{Rng, profiles::*};
use blast_rs::algo::blast::core::*;
use blast_rs::algo::blast::core::{blast_def::*, blast_encoding::*, blast_hits::*, blast_options::*, blast_program::*, blast_query_info::*, blast_seqsrc::*, blast_seqsrc_impl::*, blast_stat::*};
use std::ffi::{CString, c_void};
use std::fmt::Write;
use std::ptr::null_mut;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Side { C, Rust }

/// `f!(side, module::rust_name, oracle_symbol, (_, _))`: that function of one side.
#[macro_export]
macro_rules! f {
    ($side:expr, $($p:ident)::+, $sym:ident, ($($a:tt),*)) => {{
        let r: unsafe extern "C-unwind" fn($($a),*) -> _ = blast_rs::algo::blast::core::$($p)::+;
        if $side == $crate::common::search::Side::C {
            #[allow(unused_unsafe)]
            unsafe { $crate::common::search::same_type(r, blast_oracle::generated::$sym as *const std::ffi::c_void) }
        } else { r }
    }};
}
/// What functions that create a structure take
pub unsafe fn own<T>(p: &mut *mut T) -> &mut Option<Box<T>> { unsafe { &mut *(&raw mut *p).cast() } }
/// The scoring block of a search: the port shares it, and C's function gets the pointer
pub unsafe fn shared_block<'a>(c: &'a mut *mut BlastScoreBlk, rust: &'a mut Option<Arc<BlastScoreBlk>>) -> &'a mut Arc<BlastScoreBlk> { unsafe { match rust { Some(rust) => rust, None => &mut *(*c).cast() } } }
/// Adds a range to a list
pub unsafe fn add_range(side: Side, list: *mut *mut BlastSeqLoc, a: i32, b: i32) {
    unsafe { if side == Side::C { crate::c_fn!(oracle_blast_filter__BlastSeqLocNew: unsafe extern "C-unwind" fn(*mut *mut BlastSeqLoc, i32, i32) -> *mut BlastSeqLoc)(list, a, b); } else { blast_filter::blast_seq_loc_new(own(&mut *list), a, b) } }
}
/// The list of a context, of either side
pub unsafe fn slot(m: *mut BlastMaskLoc, i: usize) -> *mut *mut BlastSeqLoc { unsafe { (*(&raw const (*m).seqloc_array).cast::<*mut *mut BlastSeqLoc>()).add(i) } }
/// Frees a structure: with NCBI's function, or as the port does
pub unsafe fn give_back<T>(side: Side, c: *const c_void, p: Option<Box<T>>) {
    if side == Side::C { unsafe { std::mem::transmute::<*const c_void, unsafe extern "C-unwind" fn(Option<Box<T>>) -> *mut T>(c)(p) }; }
}
/// The parameters of each context, of either side
pub unsafe fn karlin(blks: *const blast_rs::algo::blast::core::blast_stat::KarlinBlks) -> *mut *mut Blast_KarlinBlk { unsafe { blks.cast::<*mut *mut Blast_KarlinBlk>().read() } }
/// A structure of either side as a pointer, for `give_back()`
pub fn given<T>(p: Option<Box<T>>) -> *mut T { p.map_or(null_mut(), Box::into_raw) }
/// Frees what `setup_queries()` or `blast_query_info_new()` made
pub unsafe fn free_info(side: Side, mut info: *mut BlastQueryInfo) { unsafe { give_back(side, blast_oracle::generated::oracle_blast_query_info__BlastQueryInfoFree as _, own(&mut info).take()) } }
pub unsafe fn same_type<T: Copy>(_: T, p: *const c_void) -> T {
    assert_eq!(size_of::<T>(), size_of_val(&p));
    unsafe { std::mem::transmute_copy(&p) }
}

pub const AA: &[u8; 28] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
pub const NA: &[u8; 16] = b"ACGTRYMKWSBDHVN-";
const TO_4NA: [u8; 16] = [1, 2, 4, 8, 5, 10, 3, 12, 9, 6, 14, 13, 11, 7, 15, 0];
pub fn encode(s: &str, protein: bool) -> Vec<u8> {
    let t: &[u8] = if protein { AA } else { NA };
    s.bytes().filter(|b| !b.is_ascii_whitespace()).map(|b| t.iter().position(|&x| x == b.to_ascii_uppercase()).unwrap_or_else(|| panic!("letter {}", b as char)) as u8).collect()
}
/// Records of a FASTA text.
pub fn fasta(text: &str, protein: bool) -> Vec<Vec<u8>> {
    text.split('>').skip(1).map(|r| encode(r.split_once('\n').unwrap().1, protein)).collect()
}

/// A database in memory. Sequences are ncbistdaa or blastna, without sentinels.
pub struct Db { pub seqs: Vec<Vec<u8>>, pub protein: bool, pub side: Side, pub source: Source }
/// What a sequence source may do beyond handing out whole sequences.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Source { Plain, /// that many foreign bases before each packed sequence, as from SRA
    Sra(u8), Masked(ESubjectMaskingType), /// only the ranges asked for
    Partial, /// a single subject, not a database
    Subjects }

unsafe extern "C-unwind" fn num(h: *mut c_void, _: *mut c_void) -> i32 { unsafe { (&*(h as *mut Db)).seqs.len() as i32 } }
unsafe extern "C-unwind" fn zero(_: *mut c_void, _: *mut c_void) -> i32 { 0 }
unsafe extern "C-unwind" fn zero8(_: *mut c_void, _: *mut c_void) -> i64 { 0 }
unsafe extern "C-unwind" fn maxlen(h: *mut c_void, _: *mut c_void) -> i32 { unsafe { (&*(h as *mut Db)).seqs.iter().map(|s| s.len()).max().unwrap() as i32 } }
unsafe extern "C-unwind" fn minlen(h: *mut c_void, _: *mut c_void) -> i32 { unsafe { (&*(h as *mut Db)).seqs.iter().map(|s| s.len()).min().unwrap() as i32 } }
unsafe extern "C-unwind" fn total(h: *mut c_void, _: *mut c_void) -> i64 { unsafe { if (*(h as *mut Db)).source == Source::Subjects { return 0 } (&*(h as *mut Db)).seqs.iter().map(|s| s.len() as i64).sum() } }
unsafe extern "C-unwind" fn avglen(h: *mut c_void, x: *mut c_void) -> i32 { unsafe { (total(h, x) / num(h, x) as i64) as i32 } }
unsafe extern "C-unwind" fn name(_: *mut c_void, _: *mut c_void) -> *const std::ffi::c_char { c"mem".as_ptr() }
unsafe extern "C-unwind" fn is_prot(h: *mut c_void, _: *mut c_void) -> u8 { unsafe { (*(h as *mut Db)).protein as u8 } }
unsafe extern "C-unwind" fn partial(h: *mut c_void, _: *mut c_void) -> u8 { unsafe { ((*(h as *mut Db)).source == Source::Partial) as u8 } }
unsafe extern "C-unwind" fn seqlen(h: *mut c_void, oid: *mut c_void) -> i32 { unsafe { (&*(h as *mut Db)).seqs[*(oid as *mut i32) as usize].len() as i32 } }
unsafe extern "C-unwind" fn get(h: *mut c_void, a: *mut BlastSeqSrcGetSeqArg) -> i16 {
    unsafe {
        let (db, a) = (&*(h as *mut Db), &mut *a);
        let Some(s) = db.seqs.get(a.oid as usize) else { return BLAST_SEQSRC_EOF as i16 };
        match &mut a.seq {
            None => { f!(db.side, blast_util::blast_seq_blk_new, oracle_blast_util__BlastSeqBlkNew, (_))(&mut a.seq); }
            Some(seq) => f!(db.side, blast_util::blast_sequence_blk_clean, oracle_blast_util__BlastSequenceBlkClean, (_))(seq),
        }
        // "Protein" asks for the form the database stores: packed for nucleotides.
        if !db.protein && (a.encoding == eBlastEncodingNcbi2na || a.encoding == eBlastEncodingProtein) {
            let extra = if let Source::Sra(n) = db.source { n as usize } else { 0 };
            let s: Vec<u8> = std::iter::repeat_n(2, extra).chain(s.iter().copied()).collect();
            let plain: Vec<u8> = s.iter().map(|&b| if b < 4 { b } else { b & 3 }).collect();
            let mut packed = if db.side == Side::C {
                let mut p: *mut u8 = null_mut();
                crate::c_fn!(oracle_blast_util__BLAST_PackDNA: unsafe extern "C-unwind" fn(*const u8, i32, EBlastEncoding, *mut *mut u8) -> i16)(plain.as_ptr(), s.len() as i32, eBlastEncodingNucleotide, &mut p);
                let packed = std::slice::from_raw_parts(p, s.len() / 4 + 1).to_vec();
                libc::free(p.cast());
                packed
            } else {
                blast_util::blast_pack_dna(&plain, eBlastEncodingNucleotide).to_vec()
            };
            // Zeros behind the sequence: s_SaveSubjectOverhangs reads up to 60 bases past the end.
            packed.resize(s.len() / 4 + 33, 0);
            let seq = a.seq.as_mut().unwrap();
            f!(db.side, blast_util::blast_seq_blk_set_compressed_sequence, oracle_blast_util__BlastSeqBlkSetCompressedSequence, (_, _))(seq, array(db.side, &packed));
            crate::blk_fields!(db.side, &mut **seq, |b| b.length = s.len() as i32);
        } else if a.encoding == eBlastEncodingNcbi4na {
            // As s_SeqDbGetSequence does: no sentinels, `sequence` is the start of the buffer.
            let mut v: Vec<u8> = s.iter().map(|&b| TO_4NA[b as usize]).chain([0]).collect();
            fence(a, &mut v, s.len());
            v.resize(v.len() + 32, 0);
            let p = array(db.side, &v);
            if db.side == Side::C {
                crate::c_fn!(oracle_blast_util__BlastSetUp_SeqBlkNew: unsafe extern "C-unwind" fn(CArray<u8>, i32, &mut Option<Box<BLAST_SequenceBlk>>, u8) -> i16)(p, s.len() as i32, &mut a.seq, 1);
            } else {
                blast_util::blast_set_up_seq_blk_new(blast_util::SequenceBuffer::Allocated(p), s.len() as i32, &mut a.seq);
            }
            let seq = a.seq.as_mut().unwrap();
            // a pointer in the structure of C, and shared memory in ours
            #[allow(clippy::clone_on_copy)]
            { crate::blk_fields!(db.side, &mut **seq, |b| b.sequence = b.sequence_start.clone()); }
        } else {
            let edge = if a.encoding == eBlastEncodingNucleotide { 15 } else { 0 };
            let mut v = s.clone();
            fence(a, &mut v, s.len());
            super::blocks::set_sequence(db.side, &mut **a.seq.as_mut().unwrap(), &v, edge);
        }
        let seq = a.seq.as_mut().unwrap();
        crate::blk_fields!(db.side, &mut **seq, |b| (b.oid, b.bases_offset) = (a.oid, 0));
        if a.encoding == eBlastEncodingNcbi2na || a.encoding == eBlastEncodingProtein {
            if let Source::Sra(n) = db.source { crate::blk_fields!(db.side, &mut **seq, |b| b.bases_offset = n) }
            if let Source::Masked(kind) = db.source {
                // What the masks leave: three pieces, each long enough for a word.
                let n = s.len() as i32;
                let (p, q) = (n / 3, 2 * n / 3);
                let mut r = [SSeqRange { left: 0, right: p }, SSeqRange { left: p + 21, right: q }, SSeqRange { left: q + 7, right: n }];
                super::blocks::set_ranges(db.side, &mut **seq, &mut r, kind);
            }
        }
        BLAST_SEQSRC_SUCCESS as i16
    }
}
/// Outside the ranges asked for the buffer holds the fence value, as CSeqDB leaves it.
unsafe fn fence(a: &BlastSeqSrcGetSeqArg, v: &mut [u8], n: usize) {
    unsafe {
        let Some(ranges) = a.ranges.as_ref().filter(|_| a.reset_ranges == 0) else { return };
        let r = std::slice::from_raw_parts(ranges.ranges.raw(), 2 * ranges.num_ranges as usize);
        for (i, v) in (0i32..).zip(&mut v[..n]) { if !r.chunks(2).any(|x| i >= x[0] && i < x[1]) { *v = 201 } }
    }
}
unsafe extern "C-unwind" fn set_ranges(_: *mut c_void, _: *mut BlastSeqSrcSetRangesArg) {}
unsafe extern "C-unwind" fn release(h: *mut c_void, a: *mut BlastSeqSrcGetSeqArg) {
    unsafe { f!((*(h as *mut Db)).side, blast_util::blast_sequence_blk_clean, oracle_blast_util__BlastSequenceBlkClean, (_))((*a).seq.as_mut().unwrap()); }
}
unsafe extern "C-unwind" fn next(h: *mut c_void, i: *mut BlastSeqSrcIterator) -> i32 {
    unsafe {
        let (n, i) = (num(h, null_mut()) as u32, &mut *i);
        if i.current_pos == u32::MAX { i.current_pos = 0 }
        i.current_pos += 1;
        if i.current_pos > n { BLAST_SEQSRC_EOF } else { i.current_pos as i32 - 1 }
    }
}
unsafe extern "C-unwind" fn reset(_: *mut c_void) {}
/// `BlastSeqSrc` of the original, whose function pointers the port has as a trait
#[repr(C)]
#[allow(non_snake_case)]
struct CBlastSeqSrc { NewFnPtr: *const c_void, DeleteFnPtr: *const c_void, CopyFnPtr: *const c_void, SetNumberOfThreads: *const c_void, GetNumSeqs: *const c_void, GetNumSeqsStats: *const c_void, GetMaxSeqLen: *const c_void, GetMinSeqLen: *const c_void, GetAvgSeqLen: *const c_void, GetTotLen: *const c_void, GetTotLenStats: *const c_void, GetName: *const c_void, GetIsProt: *const c_void, GetSupportsPartialFetching: *const c_void, SetSeqRange: *const c_void, GetSequence: *const c_void, GetSeqLen: *const c_void, ReleaseSequence: *const c_void, IterNext: *const c_void, ResetChunkIterator: *const c_void, DataStructure: *const c_void, InitErrorStr: *const c_void }
#[repr(C)]
struct CNewInfo { constructor: unsafe extern "C-unwind" fn(*mut CBlastSeqSrc, *mut c_void) -> *mut CBlastSeqSrc, argument: *mut c_void }
unsafe extern "C-unwind" fn construct(s: *mut CBlastSeqSrc, arg: *mut c_void) -> *mut CBlastSeqSrc {
    unsafe {
        let x = &mut *s;
        x.DataStructure = arg;
        x.GetNumSeqs = num as *const c_void;
        x.GetNumSeqsStats = zero as *const c_void;
        x.GetMaxSeqLen = maxlen as *const c_void;
        x.GetMinSeqLen = minlen as *const c_void;
        x.GetAvgSeqLen = avglen as *const c_void;
        x.GetTotLen = total as *const c_void;
        x.GetTotLenStats = zero8 as *const c_void;
        x.GetName = name as *const c_void;
        x.GetIsProt = is_prot as *const c_void;
        x.GetSupportsPartialFetching = partial as *const c_void;
        x.SetSeqRange = set_ranges as *const c_void;
        x.GetSequence = get as *const c_void;
        x.GetSeqLen = seqlen as *const c_void;
        x.ReleaseSequence = release as *const c_void;
        x.IterNext = next as *const c_void;
        x.ResetChunkIterator = reset as *const c_void;
        s
    }
}
/// The same functions for the port
struct Ours(*mut Db);
// SAFETY: both sides search in one thread with it
unsafe impl Send for Ours {}
unsafe impl Sync for Ours {}
impl Ours { fn at(&self) -> *mut c_void { self.0.cast() } }
impl BlastSeqSrcImpl for Ours {
    fn copy(&self) -> Option<Box<dyn BlastSeqSrcImpl>> { Some(Box::new(Ours(self.0))) }
    fn get_num_seqs(&self) -> i32 { unsafe { num(self.at(), null_mut()) } }
    fn get_num_seqs_stats(&self) -> i32 { 0 }
    fn get_max_seq_len(&self) -> i32 { unsafe { maxlen(self.at(), null_mut()) } }
    fn get_min_seq_len(&self) -> i32 { unsafe { minlen(self.at(), null_mut()) } }
    fn get_avg_seq_len(&self) -> i32 { unsafe { avglen(self.at(), null_mut()) } }
    fn get_tot_len(&self) -> i64 { unsafe { total(self.at(), null_mut()) } }
    fn get_tot_len_stats(&self) -> i64 { 0 }
    fn get_name(&self) -> &std::ffi::CStr { c"mem" }
    fn get_is_prot(&self) -> u8 { unsafe { is_prot(self.at(), null_mut()) } }
    fn get_supports_partial_fetching(&self) -> u8 { unsafe { partial(self.at(), null_mut()) } }
    fn get_sequence(&self, a: &mut BlastSeqSrcGetSeqArg) -> i16 { unsafe { get(self.at(), a) } }
    fn get_seq_len(&self, mut oid: i32) -> i32 { unsafe { seqlen(self.at(), (&raw mut oid).cast()) } }
    fn release_sequence(&self, a: &mut BlastSeqSrcGetSeqArg) { unsafe { release(self.at(), a) } }
    fn iter_next(&self, i: &mut BlastSeqSrcIterator) -> i32 { unsafe { next(self.at(), i) } }
    fn reset_chunk_iterator(&self) {}
}

/// For C's side this is a `CBlastSeqSrc`, which only C looks into
pub unsafe fn source(side: Side, db: *mut Db) -> *mut BlastSeqSrc {
    if side == Side::Rust { return Box::into_raw(BlastSeqSrc::new(Some(Box::new(Ours(db))), None)) }
    let info = CNewInfo { constructor: construct, argument: db.cast() };
    unsafe { crate::c_fn!(oracle_blast_seqsrc__BlastSeqSrcNew: unsafe extern "C-unwind" fn(*const CNewInfo) -> *mut BlastSeqSrc)(&info) }
}
pub unsafe fn free_source(side: Side, mut src: *mut BlastSeqSrc) { unsafe { give_back(side, blast_oracle::generated::oracle_blast_seqsrc__BlastSeqSrcFree as _, own(&mut src).take()) } }

type IndexOf = (Vec<u8>, Vec<Vec<u8>>, Side, bool);
thread_local! { static INDEX: std::cell::RefCell<IndexOf> = const { std::cell::RefCell::new((vec![], vec![], Side::C, false)) }; }
/// Every fourth sequence counts as outside the index (eNotIndexed).
extern "C-unwind" fn index_check(oid: i32, last: &mut i32) -> i32 { *last = 0; if oid % 4 == 3 { 2 } else { 1 } }
extern "C-unwind" fn index_end(_last: i32) {}
extern "C-unwind" fn index_seeds(oid: i32, _chunk: i32, list: &mut blast_extend::BlastInitHitList) -> std::ffi::c_ulong {
    INDEX.with(|i| unsafe {
        let (q, db, side, once) = &*i.borrow();
        let s = &db[oid as usize];
        let mut at = std::collections::HashMap::<&[u8], Vec<usize>>::new();
        for (k, w) in q.windows(16).enumerate() { if w.iter().all(|&c| c < 4) { at.entry(w).or_default().push(k) } }
        for (k, w) in s.windows(16).enumerate() { for &a in at.get(w).into_iter().flatten() {
            // For reads one seed on a byte edge for each stretch.
            if *once && (k % 4 != 0 || k >= 4 && a >= 4 && q.get(a - 4..a) == Some(&s[k - 4..k])) { continue }
            match side {
                Side::C => { crate::c_fn!(oracle_blast_extend__BLAST_SaveInitialHit: unsafe extern "C-unwind" fn(*mut c_void, i32, i32, *mut c_void) -> u8)((&raw mut *list).cast(), a as i32, k as i32, null_mut()); }
                Side::Rust => { blast_extend::blast_save_initial_hit(list, a as i32, k as i32, None); }
            }
        } }
        16
    })
}

/// An array that the core of this side frees. Nothing here may free that of C, or ask for its length
pub unsafe fn array(side: Side, s: &[u8]) -> CArray<u8> {
    unsafe {
        if side == Side::Rust { return s.into() }
        let p = libc::malloc(s.len()) as *mut u8;
        std::ptr::copy_nonoverlapping(s.as_ptr(), p, s.len());
        std::mem::transmute(p)
    }
}
/// The same with sentinels at both ends
pub unsafe fn buffer(side: Side, s: &[u8], edge: u8) -> CArray<u8> { unsafe { array(side, &[&[edge], s, &[edge], &[0; 32]].concat()) } }
/// Frees what `setup_queries()` made
pub unsafe fn free_blk(side: Side, mut blk: *mut BLAST_SequenceBlk) { unsafe { give_back(side, blast_oracle::generated::oracle_blast_util__BlastSequenceBlkFree as _, own(&mut blk).take()) } }

pub struct Opts {
    pub lut: *mut LookupTableOptions, pub qsup: *mut QuerySetUpOptions, pub word: *mut BlastInitialWordOptions, pub ext: *mut BlastExtensionOptions, pub hit: *mut BlastHitSavingOptions,
    pub score: *mut BlastScoringOptions, pub eff: *mut BlastEffectiveLengthsOptions, pub psi: *mut PSIBlastOptions, pub db: *mut BlastDatabaseOptions, pub side: Side, pub program: EBlastProgramType,
}
#[derive(Clone)]
pub struct Spec { pub program: EBlastProgramType, pub queries: Vec<Vec<u8>>, pub db: Vec<Vec<u8>>, pub filter: &'static str, pub tune: fn(&mut Opts), pub from: From, pub source: Source, pub steps: Steps,
    /// lower-case stretch in every context
    pub lower: Option<(i32, i32)> }
/// How the engine is called.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Steps { Full, /// preliminary search and traceback as separate calls, as the C++ layer does
    Two, /// seeds from a database index, here found by comparing all 16-mers
    Index }
impl Spec {
    pub fn new(program: EBlastProgramType, queries: Vec<Vec<u8>>, db: Vec<Vec<u8>>, filter: &'static str, tune: fn(&mut Opts)) -> Self { Spec { program, queries, db, filter, tune, from: From::Msa, source: Source::Plain, steps: Steps::Full, lower: None } }
}

const GENCODE1: &str = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
unsafe fn genetic_code(side: Side) -> *mut u8 {
    static ONCE: [std::sync::Once; 2] = [const { std::sync::Once::new() }; 2];
    unsafe {
        ONCE[side as usize].call_once(|| {
            let code = encode(GENCODE1, true);
            if side == Side::C {
                crate::c_fn!(oracle_gencode_singleton__GenCodeSingletonInit: unsafe extern "C-unwind" fn())();
                crate::c_fn!(oracle_gencode_singleton__GenCodeSingletonAdd: unsafe extern "C-unwind" fn(u32, *const u8) -> i16)(1, code.as_ptr());
            } else {
                gencode_singleton::gen_code_singleton_init();
                gencode_singleton::gen_code_singleton_add(1, code.first_chunk());
            }
        });
        if side == Side::C {
            crate::c_fn!(oracle_gencode_singleton__GenCodeSingletonFind: unsafe extern "C-unwind" fn(u32) -> *mut u8)(1)
        } else {
            gencode_singleton::gen_code_singleton_find(1).unwrap().as_ptr().cast_mut()
        }
    }
}

/// Query block and query info as setup_queries in blast_setup_cxx.cpp makes them.
pub unsafe fn setup_queries(side: Side, program: EBlastProgramType, queries: &[Vec<u8>]) -> (*mut BLAST_SequenceBlk, *mut BlastQueryInfo) {
    unsafe {
        let info = given(f!(side, blast_query_info::blast_query_info_new, oracle_blast_query_info__BlastQueryInfoNew, (_, _))(program, queries.len() as i32));
        let translated = f!(side, blast_program::blast_query_is_translated, oracle_blast_program__Blast_QueryIsTranslated, (_))(program) != 0;
        let protein = program & 1 != 0;
        let mut frames: Vec<Vec<u8>> = vec![];
        for q in queries {
            if translated {
                let na4: Vec<u8> = [0].into_iter().chain(q.iter().map(|&b| TO_4NA[b as usize])).chain([0; 33]).collect();
                let na4 = &na4[1..];
                let (mut out, mut off): (*mut u8, *mut u32) = (null_mut(), null_mut());
                let (mut out_owner, mut off_owner) = (None, None);
                let (len, code) = (q.len() as i32, genetic_code(side));
                if side == Side::C {
                    crate::c_fn!(oracle_blast_util__BLAST_GetAllTranslations: unsafe extern "C-unwind" fn(*const u8, EBlastEncoding, i32, *const u8, *mut *mut u8, *mut *mut u32, *mut *mut u8) -> i16)(na4.as_ptr(), eBlastEncodingNcbi4na, len, code, &mut out, &mut off, null_mut());
                } else {
                    blast_rs::algo::blast::core::blast_util::blast_get_all_translations(na4, eBlastEncodingNcbi4na, len, &*code.cast(), Some(&mut out_owner), Some(&mut off_owner), None);
                    (out, off) = (out_owner.as_mut().unwrap().as_mut_ptr(), off_owner.as_mut().unwrap().as_mut_ptr());
                }
                for i in 0..6 {
                    let (a, b) = (*off.add(i) as usize, *off.add(i + 1) as usize);
                    frames.push(std::slice::from_raw_parts(out.add(a + 1), b - a - 1).to_vec());
                }
                if side == Side::C { libc::free(out.cast()); libc::free(off.cast()) }
            } else {
                frames.push(q.clone());
                if !protein { frames.push(q.iter().rev().map(|&b| [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 13, 12, 11, 10, 14, 15][b as usize]).collect()) }
            }
        }
        // Spare zeroed contexts: with unified_p the C core reads past the last one (see port/README.md).
        let n = (*info).last_context() as usize + 1;
        let contexts = info.cast::<*mut BlastContextInfo>().add(2); // the field is private
        if side == Side::C {
            *contexts = libc::realloc((*contexts).cast(), (n + 6) * size_of::<BlastContextInfo>()).cast();
            std::ptr::write_bytes((*contexts).add(n), 0, 6);
        } else {
            let contexts = &mut *contexts.cast::<CArray<BlastContextInfo>>();
            let mut more = contexts.to_vec();
            more.resize(n + 6, BlastContextInfo::default());
            *contexts = more[..].into();
        }
        let edge = if protein || translated { 0 } else { 15 };
        let mut all = vec![];
        for (i, s) in frames.iter().enumerate() {
            let c = &mut (*info).contexts_mut()[i];
            if i > 0 { all.push(edge) }
            (c.query_offset, c.query_length, c.is_valid) = (all.len() as i32, s.len() as i32, (!s.is_empty()) as u8);
            all.extend_from_slice(s);
        }
        (*info).max_length = frames.iter().map(|s| s.len()).max().unwrap() as u32;
        (*info).min_length = frames.iter().map(|s| s.len()).min().unwrap() as u32;
        let mut blk: Option<Box<BLAST_SequenceBlk>> = None;
        f!(side, blast_util::blast_seq_blk_new, oracle_blast_util__BlastSeqBlkNew, (_))(&mut blk);
        super::blocks::set_sequence(side, &mut **blk.as_mut().unwrap(), &all, edge);
        (given(blk), info)
    }
}

pub fn hex(x: f64) -> String { if x.is_nan() { return "NaN".into() } format!("{x:e}/{:x}", x.to_bits()) }

pub unsafe fn show_hsp(o: &mut String, h: *mut BlastHSP) {
    unsafe {
        let h = &mut *h;
        let seg = |s: &BlastSeg| (s.frame, s.offset, s.end, s.gapped_start);
        write!(o, "  hsp {} id {} pos {} bits {} e {} ctx {} num {} adj {} q{:?} s{:?}", h.score, h.num_ident, h.num_positives, hex(h.bit_score), hex(h.evalue), h.context, h.num, h.comp_adjustment_method, seg(&h.query), seg(&h.subject)).unwrap();
        if let Some(g) = &mut h.gap_info { let (ops, nums) = super::gaps::script_arrays(g); for (op, n) in ops.iter().zip(nums) { write!(o, " {op}x{n}").unwrap(); } }
        let h = &*h;
        if let Some(p) = &h.pat_info { write!(o, " pat {} {}", p.index, p.length).unwrap(); }
        o.push('\n');
    }
}
pub unsafe fn show_results(o: &mut String, r: *mut BlastHSPResults) {
    unsafe {
        if r.is_null() { o.push_str("no results\n"); return }
        for q in 0..(*r).num_queries as usize {
            let l = *(*r).hit_lists_ptr().add(q);
            if l.is_null() { writeln!(o, "query {q}: -").unwrap(); continue }
            writeln!(o, "query {q}: {} lists, worst {} low {} heap {}", (*l).hsplist_count, hex((*l).worst_evalue), (*l).low_score, (*l).heapified).unwrap();
            for i in 0..(*l).hsplist_count as usize {
                let h = &**(*l).lists_ptr().add(i);
                writeln!(o, " oid {} q {} n {} best {}", h.oid, h.query_index, h.hspcnt, hex(h.best_evalue)).unwrap();
                for j in 0..h.hspcnt as usize { show_hsp(o, *h.hsps_ptr().add(j)) }
            }
        }
    }
}
pub unsafe fn free_score_blk(side: Side, mut p: *mut BlastScoreBlk) { unsafe { give_back(side, blast_oracle::generated::oracle_blast_stat__BlastScoreBlkFree as _, own(&mut p).take()) } }
/// `scale`: the factor of a search for profiles. The original leaves lambda rounded by dividing and multiplying with it, but only once
/// it had E-values to calculate.
unsafe fn show_stats(o: &mut String, sbp: *mut BlastScoreBlk, info: *mut BlastQueryInfo, scale: f64) {
    unsafe {
        for i in 0..=(*info).last_context() as usize {
            let c = &(*info).contexts()[i];
            write!(o, "ctx {i}: valid {} len {} space {} adj {}", c.is_valid, c.query_length, c.eff_searchsp, c.length_adjustment).unwrap();
            for t in [karlin(&(*sbp).kbp_std), karlin(&(*sbp).kbp_gap_std), karlin(&(*sbp).kbp_psi), karlin(&(*sbp).kbp_gap_psi)] {
                if t.is_null() || (*t.add(i)).is_null() { o.push_str(" -"); continue }
                let k = &**t.add(i);
                write!(o, " [{} {} {} {} {}]", hex(k.lambda / scale * scale), hex(k.k), hex(k.log_k), hex(k.h), hex(k.param_c)).unwrap();
            }
            o.push('\n');
        }
        writeln!(o, "scores {}..{} letters {}", (*sbp).loscore, (*sbp).hiscore, (*sbp).alphabet_size).unwrap();
    }
}

/// Where the matrices of the tests are; the original frees what it gets
fn matrix_dir(side: Side) -> blast_stat::GET_MATRIX_PATH {
    use blast_rs::algo::blast::core::c_array::CText;
    const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    extern "C-unwind" fn ours(_: blast_rs::algo::blast::core::c_array::TextRef, _: u8) -> Option<CText> { Some(DIR.as_bytes().into()) }
    unsafe extern "C-unwind" fn c(_: *const std::ffi::c_char, _: u8) -> *mut std::ffi::c_char { unsafe { libc::strdup(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/\0").as_ptr().cast()) } }
    Some(if side == Side::C { unsafe { std::mem::transmute::<unsafe extern "C-unwind" fn(*const std::ffi::c_char, u8) -> *mut std::ffi::c_char, extern "C-unwind" fn(blast_rs::algo::blast::core::c_array::TextRef, u8) -> Option<CText>>(c) } } else { ours })
}
pub fn search(side: Side, spec: &Spec) -> String {
    let mut o = String::new();
    let p = spec.program;
    unsafe {
        let code = genetic_code(side);
        let mut x = Opts { lut: null_mut(), qsup: null_mut(), word: null_mut(), ext: null_mut(), hit: null_mut(), score: null_mut(), eff: null_mut(), psi: null_mut(), db: null_mut(), side, program: p };
        f!(side, blast_options::blast_init_default_options, oracle_blast_options__BLAST_InitDefaultOptions, (_, _, _, _, _, _, _, _, _, _))(p, own(&mut x.lut), own(&mut x.qsup), own(&mut x.word), own(&mut x.ext), own(&mut x.hit), own(&mut x.score), own(&mut x.eff), own(&mut x.psi), own(&mut x.db));
        (*x.db).genetic_code = 1;
        (*x.qsup).filter_string = Some(CString::new(spec.filter).unwrap().as_c_str().into());
        // The C++ option handles set the thresholds the core leaves at 0 for profiles.
        if p & 64 != 0 { (*x.lut).threshold = if p & 32 != 0 { 13. } else { 11. } }
        (spec.tune)(&mut x);
        // Between sequences the search space of each subject replaces that of the last, also for the context that NCBI's code uses by
        // mistake (BLAST-B001; see below): its E-values have no right answer there.
        if spec.source == Source::Subjects { (*x.ext).unified_p = 0 }
        let mut msg = Messages::new(side);
        let st = with_messages!(side, blast_options::blast_validate_options, oracle_blast_options__BLAST_ValidateOptions, (A p, B &*x.ext, C &*x.score, D &*x.lut, E &*x.word, F &*x.hit; msg));
        writeln!(o, "validate {st}").unwrap();
        let mut db = Db { seqs: spec.db.clone(), protein: p & 2 != 0, side, source: spec.source };
        let src = source(side, &mut db);
        let (blk, info) = setup_queries(side, p, &spec.queries);
        if let Some((a, b)) = spec.lower {
            let m = Box::into_raw(k!(side, blast_mask_loc_new((*info).last_context() + 1)));
            for i in 0..(*m).total_size as usize { add_range(side, slot(m, i), a, b); }
            super::blocks::set_lower(side, blk, m);
        }
        let mapping = p == eBlastTypeMapping;
        if mapping && (*x.hit).paired != 0 {
            for i in 0..=(*info).last_context() as usize { (*info).contexts_mut()[i].segment_flags = if i / 2 % 2 == 0 { eFirstSegment } else { eLastSegment } as i32 }
        }
        let rps = (p & 128 != 0).then(|| rps_database(side, &spec.db, 100.));
        // C gets its own structure, as an address that only C reads
        let rps_info = rps.as_ref().map(|r| if side == Side::C { &*std::ptr::from_ref(&r.for_c).cast::<blast_rs::algo::blast::core::blast_rps::BlastRPSInfo>() } else { &r.info });
        let (mut segs, mut mask, mut sbp, mut lut) = (None, None, null_mut(), null_mut::<lookup_wrap::LookupTableWrap>());
        let st0 = with_messages!(side, blast_setup::blast_main_set_up, oracle_blast_setup__BLAST_MainSetUp, (A p, B &*x.qsup, C &*x.score, D &mut *blk, E &mut *info, F if rps.is_some() { 100. } else { 1.0 }, G Some(&mut segs), H Some(&mut mask), I own(&mut sbp); mut msg; J matrix_dir(side)));
        writeln!(o, "setup {st0}").unwrap();
        for (severity, context, message, _) in msg.list() { writeln!(o, "message {severity} {context} {message:?}").unwrap() }
        if st == 0 && st0 == 0 {
            if p & 64 != 0 {
                // As CPssmEngine does: scores of its own, always for gapped alignments.
                let mut so = (*x.score).clone();
                so.gapped_calculation = 1;
                let mut own = null_mut();
                let st = with_messages!(side, blast_setup::blast_setup_score_blk_init, oracle_blast_setup__BlastSetup_ScoreBlkInit, (A blk.as_ref(), B &mut *info, C &so, D eBlastTypePsiBlast, E crate::common::search::own(&mut own), F 1.0; mut msg; G None));
                writeln!(o, "own scores {st}").unwrap();
                let made = profile(side, &spec.queries[0], 5, 14, spec.from, own, x.psi);
                free_score_blk(side, own);
                o.push_str(&made.text);
                use_profile(side, &made, sbp);
            }
            let st = with_messages!(side, lookup_wrap::lookup_table_wrap_init, oracle_lookup_wrap__LookupTableWrapInit, (A blk.as_mut(), B &*x.lut, C x.qsup.as_ref(), D segs.as_deref(), E &*sbp, F own(&mut lut), G rps_info; msg; H if mapping { src.as_ref() } else { None }));
            writeln!(o, "lookup {st} type {}", if lut.is_null() { 99 } else { (*lut).lut_type() }).unwrap();
            if p & 256 != 0 {
                let st = with_messages!(side, blast_setup::blast_set_phi_pattern_info, oracle_blast_setup__Blast_SetPHIPatternInfo, (A p, B (*lut).table(), C &*blk, D segs.as_deref(), E &mut *info; msg));
                let i = (&*info).pattern_info.as_ref().unwrap();
                let occurrences = i.occurrences.raw();
                writeln!(o, "pattern {st} {} {}", i.num_patterns, hex(i.probability)).unwrap();
                for k in 0..i.num_patterns as usize { writeln!(o, "  at {} {}", (*occurrences.add(k)).offset, (*occurrences.add(k)).length).unwrap() }
            }
            if spec.steps == Steps::Index {
                (*lut).check_index_oid = Some(index_check);
                (*lut).read_indexed_db = Some(index_seeds);
                (*lut).end_search_indication = Some(index_end);
                INDEX.with(|i| *i.borrow_mut() = (super::blocks::residues(side, blk).to_vec(), spec.db.clone(), side, mapping));
            }
            let gapped = (*x.score).gapped_calculation;
            let filt = (&*x.hit).hsp_filt_opt.as_deref();
            let stage = |s: EBlastStage| s & filt.map_or(0, |f| if f.best_hit.is_none() { f.culling_stage } else { f.best_hit_stage });
            let (cbs, program) = ((*x.ext).composition_based_stats, p);
            if (*x.ext).unified_p != 0 {
                // For the last query NCBI's code uses the context after the last one (BLAST-B001), ours that of the query: give the
                // spare context the numbers that the last one will have. Both sides call the same functions, for the traces.
                let sizes = BlastEffectiveLengthsParameters { options: &*x.eff, real_db_length: k!(side, blast_seq_src_get_tot_len(&*src)), real_num_seqs: k!(side, blast_seq_src_get_num_seqs(&*src)) };
                if side == Side::C {
                    crate::c_fn!(oracle_blast_setup__BLAST_CalcEffLengths: unsafe extern "C-unwind" fn(EBlastProgramType, *const BlastScoringOptions, &BlastEffectiveLengthsParameters, *const BlastScoreBlk, *mut BlastQueryInfo, *mut c_void) -> i16)(p, x.score, &sizes, sbp, info, null_mut());
                    let n = (*info).last_context() as usize + 1;
                    let contexts = *info.cast::<*mut BlastContextInfo>().add(2);
                    for i in 0..6 { *contexts.add(n + i) = *contexts.add(n - 1) }
                } else {
                    blast_setup::blast_calc_eff_lengths(p, &*x.score, &sizes, sbp.as_ref(), info.as_mut(), None);
                }
            }
            let (best_hit, culling) = (filt.and_then(|f| f.best_hit.as_deref()), filt.and_then(|f| f.culling_opts.as_deref()));
            let best_hit_params = |o| f!(side, hspfilter_besthit::blast_hsp_best_hit_params_new, oracle_hspfilter_besthit__BlastHSPBestHitParamsNew, (_, _, _, _))(&*x.hit, o, cbs, gapped);
            let culling_params = |o| f!(side, hspfilter_culling::blast_hsp_culling_params_new, oracle_hspfilter_culling__BlastHSPCullingParamsNew, (_, _, _, _))(&*x.hit, o, cbs, gapped);
            let writer = if mapping {
                let q = f!(side, hspfilter_mapper::blast_hsp_mapper_params_new, oracle_hspfilter_mapper__BlastHSPMapperParamsNew, (_, _))(x.hit.as_ref(), &*x.score).unwrap();
                if side == Side::C { c_writer(crate::c_fn!(oracle_hspfilter_mapper__BlastHSPMapperInfoNew: CInfo<_>)(q), info, blk) } else { hspfilter_mapper::s_blast_hsp_mapper_paired_new(q, &*info, &*blk) }
            } else if let Some(best_hit) = best_hit.filter(|_| stage(ePrelimSearch) != 0) {
                let q = best_hit_params(best_hit);
                if side == Side::C { c_writer(crate::c_fn!(oracle_hspfilter_besthit__BlastHSPBestHitInfoNew: CInfo<_>)(q), info, blk) } else { hspfilter_besthit::s_blast_hsp_best_hit_new(q, &*info) }
            } else if let Some(culling) = culling.filter(|_| stage(ePrelimSearch) != 0) {
                let q = culling_params(culling);
                if side == Side::C { c_writer(crate::c_fn!(oracle_hspfilter_culling__BlastHSPCullingInfoNew: CInfo<_>)(q), info, blk) } else { hspfilter_culling::s_blast_hsp_culling_new(q, &*info) }
            } else {
                collector(side, x.hit, cbs, gapped, info, blk)
            };
            let stream = Stream::new(side, program, &*x.ext, spec.queries.len() as i32, writer);
            if stage(eTracebackSearch) != 0 {
                let pipe = if let Some(culling) = culling.filter(|_| best_hit.is_none()) {
                    let q = culling_params(culling);
                    if side == Side::C { c_pipe(crate::c_fn!(oracle_hspfilter_culling__BlastHSPCullingPipeInfoNew: CInfo<_>)(q), info) } else { hspfilter_culling::s_blast_hsp_culling_pipe_new(q, &*info) }
                } else {
                    let q = best_hit_params(best_hit.unwrap());
                    if side == Side::C { c_pipe(crate::c_fn!(oracle_hspfilter_besthit__BlastHSPBestHitPipeInfoNew: CInfo<_>)(q), info) } else { hspfilter_besthit::s_blast_hsp_best_hit_pipe_new(q, &*info) }
                };
                stream.register_pipe(pipe, eTracebackSearch);
            }
            let cdiag = if side == Side::C { crate::c_fn!(oracle_blast_diagnostics__Blast_DiagnosticsInit: NewDiagnostics)() } else { null_mut() };
            let shared = Mutex::new(BlastDiagnostics::default());
            let mut res = null_mut();
            let mut map = mapping.then(|| super::hits::Mapping::new(side));
            let mut shared_sbp = if side == Side::Rust { own(&mut sbp).take().map(Arc::from) } else { None };
            let st = if mapping {
                let st = swapped!(side, blast_engine::blast_run_preliminary_search, oracle_blast_engine__Blast_RunPreliminarySearch,
                    (A p, B &*blk, C &mut *info, D &*src, E &*x.score, F shared_block(&mut sbp, &mut shared_sbp), G &*lut, H &*x.word, I &*x.ext, J &*x.hit, K &*x.eff, L &*x.psi, M &*x.db; &Mutex<BlastHSPStream>, stream.rust(); *mut CStream, stream.c(); ; &Mutex<BlastDiagnostics>, &shared; *mut CDiagnostics, cdiag; ));
                stream.mapping_close(map.as_mut().unwrap());
                st
            } else if spec.steps == Steps::Two {
                let a = swapped!(side, blast_engine::blast_run_preliminary_search, oracle_blast_engine__Blast_RunPreliminarySearch,
                    (A p, B &*blk, C &mut *info, D &*src, E &*x.score, F shared_block(&mut sbp, &mut shared_sbp), G &*lut, H &*x.word, I &*x.ext, J &*x.hit, K &*x.eff, L &*x.psi, M &*x.db; &Mutex<BlastHSPStream>, stream.rust(); *mut CStream, stream.c(); ; &Mutex<BlastDiagnostics>, &shared; *mut CDiagnostics, cdiag; ));
                writeln!(o, "preliminary {a}").unwrap();
                let mut guard = if side == Side::Rust { Some(stream.rust().lock().unwrap()) } else { None };
                swapped!(side, blast_traceback::blast_run_traceback_search, oracle_blast_traceback__Blast_RunTracebackSearch,
                    (A p, B &*blk, C &mut *info, D &*src, E &*x.score, F &*x.ext, G &*x.hit, H &*x.eff, I &*x.db, J x.psi.as_ref(), K shared_block(&mut sbp, &mut shared_sbp); &mut BlastHSPStream, guard.as_mut().unwrap(); *mut CStream, stream.c(); M rps_info, N if p & 256 != 0 { Some((*lut).table()) } else { None }, O own(&mut res), P 1))
            } else { swapped!(side, blast_engine::blast_run_full_search, oracle_blast_engine__Blast_RunFullSearch,
                (A p, B &*blk, C &mut *info, D &*src, E shared_block(&mut sbp, &mut shared_sbp), F &*x.score, G &mut *lut, H &*x.word, I &*x.ext, J &*x.hit, K &*x.eff, L &*x.psi, M &*x.db; &Mutex<BlastHSPStream>, stream.rust(); *mut CStream, stream.c(); O rps_info; &mut BlastDiagnostics, &mut shared.lock().unwrap(); *mut CDiagnostics, cdiag; P own(&mut res), Q None, S None)) as i16 };
            writeln!(o, "search {st}").unwrap();
            show_stats(&mut o, shared_sbp.as_ref().map_or(sbp, |sbp| Arc::as_ptr(sbp).cast_mut()), info, if rps.is_some() { 100. } else { 1. });
            let diag = shared.lock().unwrap();
            let (u, g, c) = if side == Side::C { (&*(*cdiag).ungapped_stat, &*(*cdiag).gapped_stat, &*(*cdiag).cutoffs) } else { (&diag.ungapped_stat, &diag.gapped_stat, &diag.cutoffs) };
            writeln!(o, "ungapped {} {} {} {} {}", u.lookup_hits, u.num_seqs_lookup_hits, u.init_extends, u.good_init_extends, u.num_seqs_passed).unwrap();
            writeln!(o, "gapped {} {} {} {}", g.seqs_ungapped_passed, g.extensions, g.good_extensions, g.num_seqs_passed).unwrap();
            writeln!(o, "cutoffs {} {} {} {} {}", c.x_drop_ungapped, c.x_drop_gap, c.x_drop_gap_final, c.ungapped_cutoff, c.cutoff_score).unwrap();
            if mapping {
                show_mapping(&mut o, map.as_ref().unwrap());
            } else { show_results(&mut o, res) }
            free_results(side, res);
            drop(stream);
            if side == Side::C { crate::c_fn!(oracle_blast_diagnostics__Blast_DiagnosticsFree: FreeDiagnostics)(cdiag); }
            give_back(side, blast_oracle::generated::oracle_lookup_wrap__LookupTableWrapFree as _, own(&mut lut).take());
        }
        let _ = code;
        give_back(side, blast_oracle::generated::oracle_blast_filter__BlastSeqLocFree as _, segs);
        give_back(side, blast_oracle::generated::oracle_blast_filter__BlastMaskLocFree as _, mask);
        free_score_blk(side, sbp);
        free_blk(side, blk);
        free_info(side, info);
        free_source(side, src);
    }
    o
}

const FREQ: [(u8, u32); 20] = [(b'A', 78), (b'C', 19), (b'D', 54), (b'E', 63), (b'F', 39), (b'G', 74), (b'H', 22), (b'I', 52), (b'K', 57), (b'L', 90), (b'M', 22), (b'N', 45), (b'P', 52), (b'Q', 43), (b'R', 51), (b'S', 71), (b'T', 59), (b'V', 64), (b'W', 13), (b'Y', 32)];
pub fn random(g: &mut Rng, n: usize, protein: bool) -> Vec<u8> {
    (0..n).map(|_| {
        if !protein { return g.below(4) as u8 }
        let mut k = g.below(1000) as i64;
        for (c, w) in FREQ { k -= w as i64; if k < 0 { return AA.iter().position(|&x| x == c).unwrap() as u8 } }
        1
    }).collect()
}
/// A relative: `sub` and `indel` are rates per letter.
pub fn mutate(g: &mut Rng, s: &[u8], sub: f64, indel: f64, protein: bool) -> Vec<u8> {
    let mut o = vec![];
    for &c in s {
        let u = g.unit();
        if u < indel / 2. { continue }
        if u < indel { let n = g.range(1, 6) as usize; o.extend(random(g, n, protein)) }
        if g.unit() < sub { o.extend(random(g, 1, protein)) } else { o.push(c) }
    }
    o
}
/// Reverse translation, codons picked from the standard code.
pub fn to_dna(g: &mut Rng, s: &[u8]) -> Vec<u8> {
    let code = encode(GENCODE1, true);
    let tcag = [3u8, 1, 0, 2];
    s.iter().flat_map(|&a| {
        let c: Vec<usize> = (0..64).filter(|&i| code[i] == a).collect();
        let i = if c.is_empty() { 0 } else { c[g.below(c.len() as u64) as usize] };
        [tcag[i / 16], tcag[i / 4 % 4], tcag[i % 4]]
    }).collect()
}
#[track_caller]
pub fn compare(what: &str, spec: &Spec) -> String {
    let (c, r) = super::traced(what, || search(Side::C, spec), || search(Side::Rust, spec));
    for (i, (a, b)) in c.lines().zip(r.lines()).enumerate() { assert_eq!(a, b, "{what}: line {i}") }
    assert_eq!(c.lines().count(), r.lines().count(), "{what}");
    c
}

/// The options calls of the C++ option handles.
impl Opts {
    pub fn lookup(&mut self, megablast: bool, threshold: f64, word: i32) -> &mut Self {
        unsafe { f!(self.side, blast_options::blast_fill_lookup_table_options, oracle_blast_options__BLAST_FillLookupTableOptions, (_, _, _, _, _))(&mut *self.lut, self.program, megablast as u8, threshold, word); }
        self
    }
    pub fn template(&mut self, length: i32, kind: i32) -> &mut Self {
        unsafe { (*self.lut).mb_template_length = length; (*self.lut).mb_template_type = kind; }
        self
    }
    pub fn word(&mut self, window: i32, x: f64) -> &mut Self {
        unsafe { f!(self.side, blast_options::blast_fill_initial_word_options, oracle_blast_options__BLAST_FillInitialWordOptions, (_, _, _, _))(&mut *self.word, self.program, window, x); }
        self
    }
    pub fn extend(&mut self, greedy: i32, x: f64, x_final: f64) -> &mut Self {
        unsafe { f!(self.side, blast_options::blast_fill_extension_options, oracle_blast_options__BLAST_FillExtensionOptions, (_, _, _, _, _))(&mut *self.ext, self.program, greedy, x, x_final); }
        self
    }
    pub fn scores(&mut self, greedy: bool, penalty: i32, reward: i32, matrix: Option<&std::ffi::CStr>, open: i32, extend: i32) -> &mut Self {
        unsafe { f!(self.side, blast_options::blast_fill_scoring_options, oracle_blast_options__BLAST_FillScoringOptions, (_, _, _, _, _, _, _, _))(&mut *self.score, self.program, greedy as u8, penalty, reward, matrix.map(|m| m.into()), open, extend); }
        self
    }
    pub fn hits(&mut self, evalue: f64, size: i32, culling: i32, min_diag: i32) -> &mut Self {
        unsafe { f!(self.side, blast_options::blast_fill_hit_saving_options, oracle_blast_options__BLAST_FillHitSavingOptions, (_, _, _, _, _, _))(&mut *self.hit, evalue, size, (*self.score).gapped_calculation, culling, min_diag); }
        self
    }
    pub fn composition(&mut self, mode: i32) -> &mut Self { unsafe { (*self.ext).composition_based_stats = mode } self }
    pub fn ungapped(&mut self) -> &mut Self { unsafe { (*self.score).gapped_calculation = 0; (*self.hit).do_sum_stats = 1 } self }
    pub fn sum_stats(&mut self, on: bool, intron: i32) -> &mut Self { unsafe { (*self.hit).do_sum_stats = on as u8; (*self.hit).longest_intron = intron } self }
    fn filtering(&mut self) -> &mut BlastHSPFilteringOptions {
        unsafe {
            if (*self.hit).hsp_filt_opt.is_none() { (*self.hit).hsp_filt_opt = Some(f!(self.side, blast_options::blast_hsp_filtering_options_new, oracle_blast_options__BlastHSPFilteringOptionsNew, ())()); }
            (&mut *self.hit).hsp_filt_opt.as_deref_mut().unwrap()
        }
    }
    /// Frees all of them.
    pub unsafe fn free(&mut self) {
        use blast_oracle::generated::*;
        unsafe {
            give_back(self.side, oracle_blast_options__BlastQuerySetUpOptionsFree as _, own(&mut self.qsup).take());
            give_back(self.side, oracle_blast_options__BlastEffectiveLengthsOptionsFree as _, own(&mut self.eff).take());
            give_back(self.side, oracle_blast_options__BlastHitSavingOptionsFree as _, own(&mut self.hit).take());
            give_back(self.side, oracle_blast_options__BlastExtensionOptionsFree as _, own(&mut self.ext).take());
            give_back(self.side, oracle_blast_options__BlastInitialWordOptionsFree as _, own(&mut self.word).take());
            give_back(self.side, oracle_blast_options__BlastDatabaseOptionsFree as _, own(&mut self.db).take());
            give_back(self.side, oracle_blast_options__LookupTableOptionsFree as _, own(&mut self.lut).take());
            give_back(self.side, oracle_blast_options__BlastScoringOptionsFree as _, own(&mut self.score).take());
            give_back(self.side, oracle_blast_options__PSIBlastOptionsFree as _, own(&mut self.psi).take());
        }
    }
    pub fn culling(&mut self, n: i32) -> &mut Self {
        unsafe {
            let mut c = Some(f!(self.side, blast_options::blast_hsp_culling_options_new, oracle_blast_options__BlastHSPCullingOptionsNew, (_))(n));
            f!(self.side, blast_options::blast_hsp_filtering_options_add_culling, oracle_blast_options__BlastHSPFilteringOptions_AddCulling, (_, _, _))(self.filtering(), &mut c, eBoth);
        }
        self
    }
    pub fn best_hit(&mut self, overhang: f64, edge: f64) -> &mut Self {
        unsafe {
            let mut c = Some(f!(self.side, blast_options::blast_hsp_best_hit_options_new, oracle_blast_options__BlastHSPBestHitOptionsNew, (_, _))(overhang, edge));
            f!(self.side, blast_options::blast_hsp_filtering_options_add_best_hit, oracle_blast_options__BlastHSPFilteringOptions_AddBestHit, (_, _, _))(self.filtering(), &mut c, eBoth);
        }
        self
    }
    pub fn subject_best_hit(&mut self) -> &mut Self {
        unsafe {
            let mut c = Some(f!(self.side, blast_options::blast_hsp_subject_best_hit_options_new, oracle_blast_options__BlastHSPSubjectBestHitOptionsNew, (_))((self.program & 1) as u8));
            f!(self.side, blast_options::blast_hsp_filtering_options_add_subject_best_hit, oracle_blast_options__BlastHSPFilteringOptions_AddSubjectBestHit, (_, _))(self.filtering(), &mut c);
        }
        self
    }
    pub fn blastn(&mut self) -> &mut Self { self.lookup(false, 0., 11).word(0, 20.).extend(0, 30., 100.).scores(false, -3, 2, None, 5, 2) }
    pub fn megablast(&mut self) -> &mut Self { self.lookup(true, 0., 28).word(0, 20.).extend(1, 25., 100.).scores(true, -2, 1, None, 0, 0) }
    pub fn discontiguous(&mut self, word: i32, length: i32, kind: i32) -> &mut Self { self.lookup(true, 0., word).template(length, kind).word(40, 20.).extend(0, 30., 100.).scores(false, -3, 2, None, 5, 2) }
    pub fn pattern(&mut self, p: &std::ffi::CStr) -> &mut Self {
        unsafe { (*self.lut).phi_pattern = Some(p.into()); (*self.lut).lut_type = if self.program & 1 != 0 { ePhiLookupTable } else { ePhiNaLookupTable } }
        self
    }
    /// CMagicBlastOptionsHandle::SetRNAToGenomeDefaults
    pub fn magicblast(&mut self) -> &mut Self {
        unsafe {
            let (l, e, h) = (&mut *self.lut, &mut *self.ext, &mut *self.hit);
            (l.lut_type, l.word_size, l.threshold, l.max_db_word_count, l.stride, l.db_filter) = (eNaHashLookupTable, 18, 0., 30, 0, 1);
            (&mut *self.qsup).filtering_options.as_mut().unwrap().mask_at_hash = 1;
            (e.e_prelim_gap_ext, e.max_mismatches, e.mismatch_window, e.gap_x_dropoff) = (eJumperWithTraceback, 5, 10, 0.);
            let s = &mut *self.score;
            (s.gap_open, s.gap_extend, s.reward, s.penalty, s.gapped_calculation, s.complexity_adjusted_scoring) = (0, 4, 1, -4, 1, 0);
            (h.hitlist_size, h.cutoff_score, h.max_edit_distance, h.longest_intron, h.splice, h.paired) = (500, 0, i32::MAX, 500000, 1, 0);
        }
        self
    }
}

/// The original's description of a writer or pipe, from the parameters
type CInfo<P> = unsafe extern "C-unwind" fn(Box<P>) -> *mut c_void;

/// A writer of the original, which only the original looks into
unsafe fn c_writer(mut info: *mut c_void, query_info: *mut BlastQueryInfo, query: *mut BLAST_SequenceBlk) -> Box<BlastHSPWriter> {
    unsafe { crate::c_fn!(oracle_blast_hspstream__BlastHSPWriterNew: unsafe extern "C-unwind" fn(&mut *mut c_void, *mut BlastQueryInfo, *mut BLAST_SequenceBlk) -> Box<BlastHSPWriter>)(&mut info, query_info, query) }
}

/// A pipe of the original, which only the original looks into
unsafe fn c_pipe(info: *mut c_void, query_info: *mut BlastQueryInfo) -> Box<BlastHSPPipe> {
    unsafe {
        let mut chain = null_mut();
        crate::c_fn!(oracle_blast_hspstream__BlastHSPPipeInfo_Add: unsafe extern "C-unwind" fn(&mut *mut c_void, *mut c_void) -> *mut c_void)(&mut chain, info);
        crate::c_fn!(oracle_blast_hspstream__BlastHSPPipeNew: unsafe extern "C-unwind" fn(&mut *mut c_void, *mut BlastQueryInfo) -> Box<BlastHSPPipe>)(&mut chain, query_info)
    }
}

/// The writer that keeps all hits, on either side
pub unsafe fn collector(side: Side, hit: *const BlastHitSavingOptions, composition_based_stats: i32, gapped: u8, info: *mut BlastQueryInfo, blk: *mut BLAST_SequenceBlk) -> Box<BlastHSPWriter> {
    unsafe {
        let q = f!(side, hspfilter_collector::blast_hsp_collector_params_new, oracle_hspfilter_collector__BlastHSPCollectorParamsNew, (_, _, _))(hit.as_ref(), composition_based_stats, gapped).unwrap();
        if side == Side::C { c_writer(crate::c_fn!(oracle_hspfilter_collector__BlastHSPCollectorInfoNew: CInfo<_>)(q), info, blk) } else { hspfilter_collector::s_blast_hsp_collector_new(q) }
    }
}
