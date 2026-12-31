//! objects/seq/Delta_ext: a sequence made of parts.
//!
//! Left out, as BLAST never calls them: `AddLiteral`, `AddSeqRange`.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;
use crate::util::sequtil::CSeqUtil::{self, TCoding, TCodingType};
use crate::util::sequtil::{CSeqConvert, IPackTarget};

struct CDelta_ext_PackTarget<'a> {
    m_Obj: &'a mut CDelta_ext,
    m_GapsOK: bool,
}

impl IPackTarget for CDelta_ext_PackTarget<'_> {
    fn get_overhead(&self, coding: TCoding) -> usize {
        if coding == CSeqUtil::e_not_set { 96 } else { 128 }
    }

    fn gaps_ok(&self, _: TCodingType) -> bool {
        self.m_GapsOK
    }

    fn new_segment(&mut self, coding: TCoding, length: TSeqPos) -> &mut [u8] {
        let len = length as usize;
        let data = match coding {
            CSeqUtil::e_not_set => None,
            CSeqUtil::e_Ncbi2na => Some(CSeq_data::e_Ncbi2na(CNCBI2na(vec![0; len.div_ceil(4)]))),
            CSeqUtil::e_Ncbi4na => Some(CSeq_data::e_Ncbi4na(CNCBI4na(vec![0; len.div_ceil(2)]))),
            CSeqUtil::e_Iupacaa => Some(CSeq_data::e_Iupacaa(CIUPACaa(vec![0; len]))),
            CSeqUtil::e_Ncbi8aa => Some(CSeq_data::e_Ncbi8aa(CNCBI8aa(vec![0; len]))),
            CSeqUtil::e_Ncbieaa => Some(CSeq_data::e_Ncbieaa(CNCBIeaa(vec![0; len]))),
            CSeqUtil::e_Ncbistdaa => Some(CSeq_data::e_Ncbistdaa(CNCBIstdaa(vec![0; len]))),
            _ => unreachable!("CDelta_ext_PackTarget: unexpected coding"),
        };
        self.m_Obj.0.push(CDelta_seq::e_Literal(CSeq_literal { length, seq_data: data, ..Default::default() }));
        match self.m_Obj.0.last_mut() {
            Some(CDelta_seq::e_Literal(CSeq_literal {
                seq_data:
                    Some(
                        CSeq_data::e_Ncbi2na(CNCBI2na(x))
                        | CSeq_data::e_Ncbi4na(CNCBI4na(x))
                        | CSeq_data::e_Iupacaa(CIUPACaa(x))
                        | CSeq_data::e_Ncbi8aa(CNCBI8aa(x))
                        | CSeq_data::e_Ncbieaa(CNCBIeaa(x))
                        | CSeq_data::e_Ncbistdaa(CNCBIstdaa(x)),
                    ),
                ..
            })) => x,
            _ => &mut [],
        }
    }
}

impl CDelta_ext {
    /// Append a string into a delta sequence, splitting as appropriate in order to pack efficiently.
    pub fn add_and_split(&mut self, src: &[u8], in_format: CSeq_data_E_Choice, length: TSeqPos, gaps_ok: bool, allow_packing: bool) -> Result<(), CException> {
        use CSeq_data_E_Choice as E;
        let coding = match in_format {
            E::e_Iupacna => CSeqUtil::e_Iupacna,
            E::e_Iupacaa => CSeqUtil::e_Iupacaa,
            E::e_Ncbi4na => CSeqUtil::e_Ncbi4na,
            E::e_Ncbi8na => CSeqUtil::e_Ncbi8na,
            E::e_Ncbi8aa => CSeqUtil::e_Ncbi8aa,
            E::e_Ncbieaa => CSeqUtil::e_Ncbieaa,
            E::e_Ncbistdaa => CSeqUtil::e_Ncbistdaa,
            _ => CSeqUtil::e_not_set,
        };
        if allow_packing {
            let mut dst = CDelta_ext_PackTarget { m_Obj: self, m_GapsOK: gaps_ok };
            CSeqConvert::pack_target(src, coding, &mut dst, length)?;
        } else {
            let data = CSeq_data::new(src.to_vec(), in_format)?;
            self.0.push(CDelta_seq::e_Literal(CSeq_literal { length, seq_data: Some(data), ..Default::default() }));
        }
        Ok(())
    }
}
