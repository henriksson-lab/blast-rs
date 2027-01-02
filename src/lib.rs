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
//! [`Error`]; a state that shouldn't happen is one of the kind [`ErrorKind::Internal`], unless the program is built with
//! `panic = "abort"`. Nothing is printed, except Rust's own message for a panic, and no server is contacted.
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
// Functions have the arguments, modules and types the names, and constants the digits of the original.
#![allow(
    clippy::too_many_arguments,
    clippy::module_inception,
    clippy::enum_variant_names,
    clippy::should_implement_trait,
    clippy::excessive_precision,
    clippy::approx_constant
)]
// `!(a > b)` is as in the original also true for NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord)]
// `Arc` stands for `CRef` and `shared_ptr`, also where the data stays in one thread.
#![allow(clippy::arc_with_non_send_sync)]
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
// exported macros have to be in modules that no macro makes. The toolkit below them is the crate `ncbi-toolkit`.

#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod algo;
#[cfg(feature = "internals")]
#[doc(hidden)]
pub mod app;

#[cfg(not(feature = "internals"))]
mod algo;
#[cfg(not(feature = "internals"))]
mod app;
