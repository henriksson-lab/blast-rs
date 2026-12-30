//! app: the programs. The original builds a program from each; here they are subcommands of one binary (`src/cli.rs`).
pub mod blast;
#[cfg(feature = "cli")]
pub mod blastdb;
#[cfg(all(feature = "cli", feature = "vdb"))]
pub mod blastvdb;
#[cfg(feature = "cli")]
pub mod dustmasker;
#[cfg(feature = "cli")]
pub mod igblast;
#[cfg(feature = "cli")]
pub mod magicblast;
#[cfg(feature = "cli")]
pub mod segmasker;
#[cfg(feature = "cli")]
pub mod winmasker;
