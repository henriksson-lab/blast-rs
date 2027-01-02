//! The parts of the NCBI C++ Toolkit that BLAST+ 2.17.0 uses, in Rust: a translation, function by function. It is not made or endorsed
//! by NCBI.
//!
//! | Module | What |
//! |---|---|
//! | [`corelib`] | exceptions, diagnostics, strings, streams, files, command line arguments, configuration |
//! | [`util`] | compression, checksums, sequence codes, bit sets, line readers, LMDB |
//! | [`serial`] | ASN.1 text and binary, XML and JSON of objects |
//! | [`objects`] | the data model: sequences, ids, locations, alignments, features ... |
//! | [`objmgr`] | the object manager: scopes, sequence handles, data loaders |
//! | [`objtools`] | FASTA and alignment readers, BLAST databases (`objtools::blast`), report formats, data loaders |
//! | [`connect`] | connections to NCBI's services |
//!
//! Files mirror the original source tree. Functions, fields and variables are snake_case; type, enum and constant names are kept as in
//! C++. Text is `Vec<u8>` ([`corelib::string`]), and errors are [`corelib::ncbiexpt::CException`]. The interface is as low-level as the
//! original's, partly `unsafe`, and changes without notice. For searches and databases use the crate `blast-rs`.
//!
//! # Features
//!
//! - `remote`: secure connections
//! - `vdb`: SRA runs and WGS projects (`sra`), with NCBI's VDB library; see `build.rs` for where it is looked for
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
// Functions have the arguments and types, and modules and types the names of the original.
#![allow(
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::module_inception,
    clippy::enum_variant_names,
    clippy::should_implement_trait,
    clippy::upper_case_acronyms,
    clippy::new_ret_no_self,
    clippy::new_without_default
)]
// The choices of the data model are as large as in its specification.
#![allow(clippy::large_enum_variant)]
// `..Default::default()` also where there are no other fields: new versions of the specification add some.
#![allow(clippy::needless_update)]
// `Arc` stands for `CRef` and `shared_ptr`, also where the data stays in one thread.
#![allow(clippy::arc_with_non_send_sync)]
// First pass: C function bodies are carried over as they are.
#![allow(unsafe_op_in_unsafe_fn, static_mut_refs, unused_assignments, unused_labels, unreachable_code)]

pub mod c_compat;
pub mod c_number;
pub mod c_qsort;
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
