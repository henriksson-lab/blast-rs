//! Port of `include/algo/blast/core/blast_hspfilter.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_hits::{BlastHSPList, BlastHSPResults};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;

// ===== include/algo/blast/core/blast_hspfilter.h =====

/// Function pointer typedef to implement hsp_writer
pub type BlastHSPWriterNewFn = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastQueryInfo, *mut BLAST_SequenceBlk) -> *mut BlastHSPWriter>;

pub type BlastHSPWriterFreeFn = Option<unsafe extern "C-unwind" fn(*mut BlastHSPWriter) -> *mut BlastHSPWriter>;

pub type BlastHSPWriterInitFn = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut c_void) -> i32>;

pub type BlastHSPWriterRunFn = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastHSPList) -> i32>;

pub type BlastHSPWriterFinalFn = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut c_void) -> i32>;

/// ADT definition of BlastHSPWriter
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPWriter {
    /// data structure
    pub data: *mut c_void,
    pub init_fn_ptr: BlastHSPWriterInitFn,
    pub run_fn_ptr: BlastHSPWriterRunFn,
    pub final_fn_ptr: BlastHSPWriterFinalFn,
    pub free_fn_ptr: BlastHSPWriterFreeFn,
}

/// A wrap of data structure used to create a writer
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPWriterInfo {
    pub params: *mut c_void,
    pub new_fn_ptr: BlastHSPWriterNewFn,
}

/// Function pointer typedef to implement hsp_pipe
pub type BlastHSPPipeNewFn = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastQueryInfo) -> *mut BlastHSPPipe>;

pub type BlastHSPPipeFreeFn = Option<unsafe extern "C-unwind" fn(*mut BlastHSPPipe) -> *mut BlastHSPPipe>;

pub type BlastHSPPipeRunFn = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastHSPResults) -> i32>;

/// ADT definition of BlastHSPPipe
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPPipe {
    /// data structure
    pub data: *mut c_void,
    pub run_fn_ptr: BlastHSPPipeRunFn,
    pub free_fn_ptr: BlastHSPPipeFreeFn,
    /// the next pipe in chain
    pub next: *mut BlastHSPPipe,
}

/// A wrap of data structure used to create a pipe
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPPipeInfo {
    pub params: *mut c_void,
    pub new_fn_ptr: BlastHSPPipeNewFn,
    /// the next pipe inf in chain
    pub next: *mut BlastHSPPipeInfo,
}
