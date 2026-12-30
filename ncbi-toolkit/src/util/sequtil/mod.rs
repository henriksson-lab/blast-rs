//! util/sequtil: sequence encodings and conversions between them.
pub mod sequtil;
pub mod sequtil_convert;
mod sequtil_convert_imp;
pub mod sequtil_expt;
pub mod sequtil_manip;
mod sequtil_shared;
mod sequtil_tables;

pub use sequtil::CSeqUtil;
pub use sequtil_convert::{CSeqConvert, IPackTarget};
pub use sequtil_expt::CSeqUtilException;
pub use sequtil_manip::CSeqManip;
