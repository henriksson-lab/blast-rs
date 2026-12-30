//! NCBI data model types. The list is written by tools/gen_asn.py.
pub mod general;
pub mod biblio;
pub mod medline;
pub mod r#pub;
pub mod seqloc;
pub mod seqcode;
pub mod seqfeat;
pub mod seqblock;
pub mod seqres;
pub mod seqtable;
pub mod seqalign;
pub mod seq;
pub mod seqset;
pub mod blastdb;
pub mod scoremat;
pub mod blast;
pub mod blastxml;
pub mod seqsplit;
pub mod id1;
pub mod id2;
pub mod blastxml2;

pub use general::*;
pub use biblio::*;
pub use medline::*;
pub use r#pub::*;
pub use seqloc::*;
pub use seqcode::*;
pub use seqfeat::*;
pub use seqblock::*;
pub use seqres::*;
pub use seqtable::*;
pub use seqalign::*;
pub use seq::*;
pub use seqset::*;
pub use blastdb::*;
pub use scoremat::*;
pub use blast::*;
pub use blastxml::*;
pub use seqsplit::*;
pub use id1::*;
pub use id2::*;

/// Sequence positions and lengths.
pub type TSeqPos = u32;
pub type TSignedSeqPos = i32;
/// `Int8`, as in builds with NCBI_INT8_GI.
pub type TIntId = i64;
pub type TGi = TIntId;
pub const ZERO_GI: TGi = 0;
pub const INVALID_TAX_ID: TTaxId = -1;
pub type TEntrezId = TIntId;
pub type TTaxId = i32;
