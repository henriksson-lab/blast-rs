//! Verbatim Rust port of NCBI BLAST+ 2.17.0 and IgBLAST. `examples/search.rs` shows a search.
//!
//! Files mirror the original source tree. Functions, fields and variables are
//! snake_case; type, enum and constant names are kept exactly as in C.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
#![allow(clippy::all)]
// First pass: C function bodies are carried over as they are.
#![allow(unsafe_op_in_unsafe_fn, static_mut_refs, unused_assignments, unused_labels, unreachable_code)]

pub mod algo;
#[cfg(feature = "cli")]
pub mod app;
pub mod c_compat;
pub mod connect;
pub mod corelib;
pub mod db;
pub mod html;
pub mod objects;
pub mod objmgr;
pub mod objtools;
pub mod serial;
#[cfg(feature = "vdb")]
pub mod sra;
pub mod util;
