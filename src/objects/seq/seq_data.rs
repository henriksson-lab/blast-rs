//! objects/seq/Seq_data: a sequence in one of the encodings.
use super::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;

impl CSeq_data {
    /// Constructor from a string or a vector.
    pub fn new(value: Vec<u8>, index: CSeq_data_E_Choice) -> Result<CSeq_data, CException> {
        use CSeq_data_E_Choice as E;
        Ok(match index {
            E::e_Iupacna => CSeq_data::e_Iupacna(CIUPACna(value)),
            E::e_Iupacaa => CSeq_data::e_Iupacaa(CIUPACaa(value)),
            E::e_Ncbi2na => CSeq_data::e_Ncbi2na(CNCBI2na(value)),
            E::e_Ncbi4na => CSeq_data::e_Ncbi4na(CNCBI4na(value)),
            E::e_Ncbi8na => CSeq_data::e_Ncbi8na(CNCBI8na(value)),
            E::e_Ncbipna => CSeq_data::e_Ncbipna(CNCBIpna(value)),
            E::e_Ncbi8aa => CSeq_data::e_Ncbi8aa(CNCBI8aa(value)),
            E::e_Ncbieaa => CSeq_data::e_Ncbieaa(CNCBIeaa(value)),
            E::e_Ncbipaa => CSeq_data::e_Ncbipaa(CNCBIpaa(value)),
            E::e_Ncbistdaa => CSeq_data::e_Ncbistdaa(CNCBIstdaa(value)),
            _ => NCBI_THROW!(CException, eUnknown, "CSeq_data constructor: Invalid E_Choice index"),
        })
    }
}
