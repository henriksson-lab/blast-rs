//! Hits, lists and results as pointers, which both sides can make and free, and the stream, whose structure differs.
use super::search::{Side, give_back, own};
use crate::c_fn;
use blast_rs::algo::blast::core::{blast_def::EBlastStage, blast_hits::*, blast_hspfilter::{BlastHSPPipe, BlastHSPWriter}, blast_hspstream::*, blast_options::BlastExtensionOptions, blast_program::EBlastProgramType, ncbi_std::Boolean, spliced_hits::*};
use std::ffi::c_void;
use std::ptr::null_mut;
use std::sync::Mutex;

pub unsafe fn free_hsp(s: Side, mut p: *mut BlastHSP) { unsafe { give_back(s, blast_oracle::generated::oracle_blast_hits__Blast_HSPFree as _, own(&mut p).take()) } }
pub unsafe fn free_list(s: Side, mut p: *mut BlastHSPList) { unsafe { give_back(s, blast_oracle::generated::oracle_blast_hits__Blast_HSPListFree as _, own(&mut p).take()) } }
pub unsafe fn free_hit_list(s: Side, mut p: *mut BlastHitList) { unsafe { give_back(s, blast_oracle::generated::oracle_blast_hits__Blast_HitListFree as _, own(&mut p).take()) } }
pub unsafe fn free_results(s: Side, mut p: *mut BlastHSPResults) { unsafe { give_back(s, blast_oracle::generated::oracle_blast_hits__Blast_HSPResultsFree as _, own(&mut p).take()) } }

/// The beginning of the structure of blast_hspstream.h
#[repr(C)]
pub struct CStream { program: EBlastProgramType, num_hsplists: i32, num_hsplists_alloc: i32, sorted_hsplists: *mut *mut BlastHSPList, results: *mut BlastHSPResults }

/// A stream of either side
pub enum Stream { C(*mut CStream), Rust(Mutex<BlastHSPStream>) }
type Close = unsafe extern "C-unwind" fn(*mut CStream);
type FromStream = unsafe extern "C-unwind" fn(*mut CStream, u32, Box<SBlastHitsParameters>) -> *mut BlastHSPResults;
type FromStreamLimit = unsafe extern "C-unwind" fn(*mut CStream, u32, Box<SBlastHitsParameters>, u32, *mut Boolean) -> *mut BlastHSPResults;
impl Stream {
    pub unsafe fn new(s: Side, program: EBlastProgramType, ext: &BlastExtensionOptions, queries: i32, writer: Box<BlastHSPWriter>) -> Self {
        match s {
            Side::C => Stream::C(unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamNew: unsafe extern "C-unwind" fn(EBlastProgramType, &BlastExtensionOptions, Boolean, i32, Box<BlastHSPWriter>) -> *mut CStream)(program, ext, 1, queries, writer) }),
            Side::Rust => Stream::Rust(Mutex::new(blast_hsp_stream_new(program, ext, 1, queries, Some(writer)))),
        }
    }
    /// For the functions of NCBI
    pub fn c(&self) -> *mut CStream { if let Stream::C(p) = self { *p } else { null_mut() } }
    /// For those of the port
    pub fn rust(&self) -> &Mutex<BlastHSPStream> { if let Stream::Rust(stream) = self { stream } else { panic!("NCBI's stream") } }
    /// The results collected so far
    pub fn results(&self) -> *mut BlastHSPResults {
        match self { Stream::C(p) => unsafe { (**p).results }, Stream::Rust(stream) => &raw mut *stream.lock().unwrap().results }
    }
    pub unsafe fn register_pipe(&self, pipe: Box<BlastHSPPipe>, stage: EBlastStage) -> i32 {
        match self {
            Stream::C(p) => unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamRegisterPipe: unsafe extern "C-unwind" fn(*mut CStream, Box<BlastHSPPipe>, EBlastStage) -> i32)(*p, pipe, stage) },
            Stream::Rust(stream) => blast_hsp_stream_register_pipe(&mut stream.lock().unwrap(), Some(pipe), stage),
        }
    }
    pub unsafe fn write(&self, mut list: *mut BlastHSPList) -> i32 {
        match self {
            Stream::C(p) => unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamWrite: unsafe extern "C-unwind" fn(*mut CStream, &mut *mut BlastHSPList) -> i32)(*p, &mut list) },
            Stream::Rust(stream) => blast_hsp_stream_write(stream, unsafe { own(&mut list) }),
        }
    }
    pub unsafe fn read(&self, list: &mut *mut BlastHSPList) -> i32 {
        match self {
            Stream::C(p) => unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamRead: unsafe extern "C-unwind" fn(*mut CStream, &mut *mut BlastHSPList) -> i32)(*p, list) },
            Stream::Rust(stream) => blast_hsp_stream_read(&mut stream.lock().unwrap(), unsafe { own(list) }),
        }
    }
    pub unsafe fn simple_close(&self) {
        match self {
            Stream::C(p) => unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamSimpleClose: Close)(*p) },
            Stream::Rust(stream) => blast_hsp_stream_simple_close(&mut stream.lock().unwrap()),
        }
    }
    pub unsafe fn cbs_close(&self, size: i32) {
        match self {
            Stream::C(p) => unsafe { c_fn!(oracle_blast_hspstream__BlastHSPCBSStreamClose: unsafe extern "C-unwind" fn(*mut CStream, i32))(*p, size) },
            Stream::Rust(stream) => blast_hspcbs_stream_close(&mut stream.lock().unwrap(), size),
        }
    }
    pub unsafe fn mapping_close(&self, map: &mut Mapping) {
        match (self, map) {
            (Stream::C(p), Mapping::C(map)) => unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamMappingClose: unsafe extern "C-unwind" fn(*mut CStream, *mut CMapping))(*p, *map) },
            (Stream::Rust(stream), Mapping::Rust(map)) => blast_hsp_stream_mapping_close(&mut stream.lock().unwrap(), map),
            _ => panic!("the sides differ"),
        }
    }
    /// `over`: the queries with more hits than `limit`, if the function for that is to be called
    pub unsafe fn to_results(&self, queries: u32, hits: Box<SBlastHitsParameters>, limit: u32, over: &mut [Boolean], ex: bool) -> *mut BlastHSPResults {
        match self {
            Stream::C(p) => unsafe {
                if limit == 0 { c_fn!(oracle_blast_hits__Blast_HSPResultsFromHSPStream: FromStream)(*p, queries, hits) }
                else if ex { c_fn!(oracle_blast_hits__Blast_HSPResultsFromHSPStreamWithLimitEx: FromStreamLimit)(*p, queries, hits, limit, over.as_mut_ptr()) }
                else { c_fn!(oracle_blast_hits__Blast_HSPResultsFromHSPStreamWithLimit: FromStreamLimit)(*p, queries, hits, limit, over.as_mut_ptr()) }
            },
            Stream::Rust(stream) => {
                let stream = &mut stream.lock().unwrap();
                Box::into_raw(if limit == 0 { blast_hsp_results_from_hsp_stream(stream, queries as usize, &hits) }
                    else if ex { blast_hsp_results_from_hsp_stream_with_limit_ex(stream, queries, hits, limit, Some(over)) }
                    else { blast_hsp_results_from_hsp_stream_with_limit(stream, queries, hits, limit, Some(&mut over[0])) })
            }
        }
    }
}
impl Drop for Stream {
    fn drop(&mut self) {
        if let Stream::C(p) = self { unsafe { c_fn!(oracle_blast_hspstream__BlastHSPStreamFree: unsafe extern "C-unwind" fn(*mut CStream) -> *mut c_void)(*p); } }
    }
}

/// NCBI's HSPChain
#[repr(C)]
pub struct CChain {
    pub context: i32,
    pub oid: i32,
    pub score: i32,
    pub hsps: Option<Box<HSPContainer>>,
    pub count: i32,
    pub pair: *mut CChain,
    pub pair_conf: u8,
    pub adapter: i32,
    pub poly_a: i32,
    pub next: *mut CChain,
}
/// NCBI's BlastMappingResults
#[repr(C)]
pub struct CMapping {
    pub num_queries: i32,
    pub chain_array: *mut *mut CChain,
}
pub enum Mapping {
    C(*mut CMapping),
    Rust(BlastMappingResults),
}
/// A chain of either side: what it says, and the score of its pair
pub struct ChainView<'a> {
    pub context: i32,
    pub oid: i32,
    pub score: i32,
    pub count: i32,
    pub pair_conf: u8,
    pub adapter: i32,
    pub poly_a: i32,
    pub pair: Option<i32>,
    pub hits: Vec<&'a BlastHSP>,
}
/// The list that begins with this chain of NCBI's
pub unsafe fn c_list<'a>(mut c: *mut CChain) -> Vec<ChainView<'a>> {
    let mut v = vec![];
    unsafe {
        while !c.is_null() {
            let x = &*c;
            let hits = std::iter::successors(x.hsps.as_deref(), |h| h.next.as_deref()).map(HSPContainer::hsp).collect();
            v.push(ChainView { context: x.context, oid: x.oid, score: x.score, count: x.count, pair_conf: x.pair_conf, adapter: x.adapter, poly_a: x.poly_a, pair: x.pair.as_ref().map(|p| p.score), hits });
            c = x.next;
        }
    }
    v
}
pub fn rust_list(chains: &HSPChains, first: Option<ChainId>) -> Vec<ChainView<'_>> {
    chains.list(first).map(|(_, x)| ChainView { context: x.context, oid: x.oid, score: x.score, count: x.count, pair_conf: x.pair_conf, adapter: x.adapter, poly_a: x.poly_a, pair: x.pair.map(|p| chains[p].score), hits: x.hits().collect() }).collect()
}
impl Mapping {
    pub unsafe fn new(s: Side) -> Self {
        if s == Side::C { Mapping::C(unsafe { c_fn!(oracle_spliced_hits__Blast_MappingResultsNew: unsafe extern "C-unwind" fn() -> *mut CMapping)() }) } else { Mapping::Rust(BlastMappingResults::default()) }
    }
    /// The chains of each read
    pub unsafe fn lists(&self) -> Vec<Vec<ChainView<'_>>> {
        match self {
            Mapping::C(m) => unsafe { (0..(**m).num_queries as usize).map(|q| c_list(*(**m).chain_array.add(q))).collect() },
            Mapping::Rust(m) => m.chain_array.iter().map(|&first| rust_list(&m.chains, first)).collect(),
        }
    }
}
impl Drop for Mapping {
    fn drop(&mut self) {
        if let Mapping::C(m) = self { unsafe { c_fn!(oracle_spliced_hits__Blast_MappingResultsFree: unsafe extern "C-unwind" fn(*mut CMapping) -> *mut CMapping)(*m); } }
    }
}
