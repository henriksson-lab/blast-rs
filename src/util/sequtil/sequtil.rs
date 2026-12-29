//! util/sequtil/sequtil: the sequence encodings.

/// The class only holds an enum and a function, hence a module.
pub mod CSeqUtil {
    use crate::NCBI_THROW;
    use crate::corelib::ncbiexpt::CException;
    use crate::util::sequtil::CSeqUtilException;

    /// Sequence encodings
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
    pub enum ECoding {
        #[default]
        e_not_set = 0,
        e_Iupacna,
        e_Ncbi2na,
        /// 2 bits per char
        e_Ncbi2na_expand,
        e_Ncbi4na,
        /// 4 bits per char (same as 8na)
        e_Ncbi4na_expand,
        e_Ncbi8na,
        e_Iupacaa,
        e_Ncbi8aa,
        e_Ncbieaa,
        e_Ncbistdaa,
    }
    pub use ECoding::*;

    pub const kNumCodings: usize = 10;

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub enum ECodingType {
        e_CodingType_Na,
        e_CodingType_Aa,
    }
    pub use ECodingType::*;

    pub type TCoding = ECoding;
    pub type TCodingType = ECodingType;

    pub fn get_coding_type(coding: TCoding) -> Result<ECodingType, CException> {
        match coding {
            e_Iupacna | e_Ncbi2na | e_Ncbi2na_expand | e_Ncbi4na | e_Ncbi4na_expand | e_Ncbi8na => Ok(e_CodingType_Na),
            e_Iupacaa | e_Ncbi8aa | e_Ncbieaa | e_Ncbistdaa => Ok(e_CodingType_Aa),
            e_not_set => NCBI_THROW!(CSeqUtilException, eBadParameter = "One or more parameters passed are invalid", ""),
        }
    }
}
