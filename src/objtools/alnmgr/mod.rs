//! objtools/alnmgr: alignments seen as rows of residues and gaps, and merging of pairwise alignments.
//!
//! Left out, as BLAST's programs never call them: the printers (`alnmapprint`, `alnvecprint`), and everything
//! made around `CPairwiseAln`, `CSparseAln`, `CAlnContainer` and `CScoreBuilderBase`.
pub mod alnexception;
pub mod alnmap;
pub mod alnmatch;
pub mod alnmerger;
pub mod alnmix;
pub mod alnsegments;
pub mod alnseq;
pub mod alnvec;

pub use alnexception::CAlnException;
pub use alnmap::*;
pub use alnmix::CAlnMix;
pub use alnvec::CAlnVec;
