//! app: the programs. The original builds a program from each; here they are subcommands of one binary (`src/main.rs`).
pub mod blast;
pub mod blastdb;
#[cfg(feature = "vdb")]
pub mod blastvdb;
pub mod dustmasker;
pub mod igblast;
pub mod magicblast;
pub mod segmasker;
pub mod winmasker;
