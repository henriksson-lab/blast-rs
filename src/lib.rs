//! Verbatim Rust port of the NCBI BLAST+ 2.17.0 core.
//!
//! Files mirror the C source tree. Functions, fields and variables are
//! snake_case; type, enum and constant names are kept exactly as in C.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
#![allow(clippy::all)]
// First pass: C function bodies are carried over as they are.
#![allow(unsafe_op_in_unsafe_fn, static_mut_refs, unused_assignments, unused_labels, unreachable_code)]

pub mod algo;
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
pub mod util;
