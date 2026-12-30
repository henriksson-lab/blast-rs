//! algo/blast/vdb: searches of SRA runs and WGS projects in the format of NCBI's VDB library.
//!
//! That library isn't part of BLAST and is linked to, as the original does. This needs the feature `vdb`.
pub mod blastn_vdb_args;
pub mod common_priv;
pub mod error_priv;
pub mod seqsrc_vdb;
pub mod tblastn_vdb_args;
pub mod vdb2blast_util;
pub mod vdb_blast;
pub mod vdb_priv;
pub mod vdbalias;
pub mod vdbblast_local;
pub mod vdbsequtil;
