//! NCBI BLAST+ 2.17.0 in Rust: searches in databases or in sequences in memory.
//!
//! ```no_run
//! use blast_rs::{Database, Molecule, Search, Task, read_fasta};
//!
//! let queries = read_fasta(std::io::BufReader::new(std::fs::File::open("queries.fa")?))?;
//! let db = Database::open("path/to/db", Molecule::Protein)?;
//! let results = Search::new(Task::Blastp).evalue(1e-5).max_hits(50).threads(8).run(&queries, &db)?;
//! for query in &results {
//!     for hit in &query.hits {
//!         println!("{} {} {:e}", query.query_id, hit.accession, hit.hsps[0].evalue);
//!     }
//! }
//! # Ok::<(), blast_rs::Error>(())
//! ```
//!
//! [`Search`] has the settings, [`Database`] opens or makes databases, [`QueryHits`] are the results. Everything that can fail returns an
//! [`Error`]; a panic is a fault of this crate, though for now some states that shouldn't happen still end that way. Nothing is
//! printed, and no server is contacted.
//!
//! Without optimization it is very slow. To have it optimized also in debug builds, put this in `Cargo.toml`:
//!
//! ```toml
//! [profile.dev.package.blast-rs]
//! opt-level = 3
//! ```
//!
//! # Features
//!
//! - `cli`: the programs (`blastp`, `makeblastdb` ...) as subcommands of the binary `blast-rs`
//! - `remote`: secure connections, for the programs that contact NCBI
//! - `vdb`: searches of SRA runs and WGS projects with the programs; needs NCBI's VDB library
//! - `internals`: makes the translated modules public. They are not part of the interface, and change without notice.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
#![allow(clippy::all)]
// First pass: C function bodies are carried over as they are.
#![allow(unsafe_op_in_unsafe_fn, static_mut_refs, unused_assignments, unused_labels, unreachable_code)]
// What only the programs and the tests use is still there without them.
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports, unused_macros, private_interfaces, private_bounds))]

mod interface;
pub use interface::*;

#[cfg(feature = "cli")]
pub mod cli;

// The translated modules. Files mirror the original source tree. Functions, fields and variables are snake_case; type, enum and constant
// names are kept exactly as in C. Each is there twice, because the visibility can't depend on a feature, nor can a macro write them:
// exported macros have to be in modules that no macro makes.

#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod algo;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod app;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod c_compat;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod connect;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod corelib;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod db;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod html;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod objects;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod objmgr;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod objtools;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod serial;
#[cfg(all(feature = "internals", feature = "vdb"))]
#[doc(hidden)]
pub mod sra;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod util;

#[cfg(not(feature = "internals"))]
mod algo;
#[cfg(not(feature = "internals"))]
mod app;
#[cfg(not(feature = "internals"))]
mod c_compat;
#[cfg(not(feature = "internals"))]
mod connect;
#[cfg(not(feature = "internals"))]
mod corelib;
#[cfg(not(feature = "internals"))]
mod db;
#[cfg(not(feature = "internals"))]
mod html;
#[cfg(not(feature = "internals"))]
mod objects;
#[cfg(not(feature = "internals"))]
mod objmgr;
#[cfg(not(feature = "internals"))]
mod objtools;
#[cfg(not(feature = "internals"))]
mod serial;
#[cfg(all(not(feature = "internals"), feature = "vdb"))]
mod sra;
#[cfg(not(feature = "internals"))]
mod util;
