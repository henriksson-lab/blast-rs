//! objects/scoremat/Pssm, PssmWithParameters: methods of position-specific scoring matrices.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq::seqport_util::CSeqportUtil;
use crate::objects::seq::{CSeq_data, CSeq_data_E_Choice};
use crate::objects::seqset::CSeq_entry;

macro_rules! PSSM_STAT {
    ($($get:ident $set:ident, |$f:ident| $value:expr, $field:ident, $($wrap:ident)?;)*) => { $(
        pub fn $get(&self) -> f64 {
            self.final_data.as_ref().map_or(Self::kInvalidStat, |$f| $value)
        }
        pub fn $set(&mut self, val: f64) {
            self.final_data.get_or_insert_default().$field = $($wrap)?(val);
        }
    )* };
}

impl CPssm {
    /// Value of statistical parameters that are not set
    pub const kInvalidStat: f64 = 0.0;

    PSSM_STAT! {
        get_lambda set_lambda, |f| f.lambda, lambda, ;
        get_kappa set_kappa, |f| f.kappa, kappa, ;
        get_h set_h, |f| f.h, h, ;
        get_lambda_ungapped set_lambda_ungapped, |f| f.lambda_ungapped.unwrap_or(Self::kInvalidStat), lambda_ungapped, Some;
        get_kappa_ungapped set_kappa_ungapped, |f| f.kappa_ungapped.unwrap_or(Self::kInvalidStat), kappa_ungapped, Some;
        get_h_ungapped set_h_ungapped, |f| f.h_ungapped.unwrap_or(Self::kInvalidStat), h_ungapped, Some;
    }

    /// Return the query length or 0 if no query is available
    pub fn get_query_length(&self) -> usize {
        match &self.query {
            Some(CSeq_entry::e_Seq(seq)) => seq.inst.length.unwrap_or(0) as usize,
            _ => 0,
        }
    }

    /// Retrieve the query sequence data in ncbistdaa format; it will be empty if there is no sequence
    /// data available
    pub fn get_query_sequence_data(&self) -> Result<Vec<u8>, CException> {
        let Some(CSeq_entry::e_Seq(seq)) = &self.query else {
            return Ok(vec![]);
        };
        match &seq.inst.seq_data {
            None => Ok(vec![]),
            Some(CSeq_data::e_Ncbistdaa(data)) => Ok(data.0.clone()),
            Some(seq_data) => {
                let mut ncbistdaa = CSeq_data::default();
                CSeqportUtil::convert(seq_data, &mut ncbistdaa, CSeq_data_E_Choice::e_Ncbistdaa, 0, 0)?;
                Ok(match ncbistdaa {
                    CSeq_data::e_Ncbistdaa(data) => data.0,
                    _ => vec![],
                })
            }
        }
    }
}

impl CPssmWithParameters {
    /// Is there a query in this PSSM?
    pub fn has_query(&self) -> bool {
        self.pssm.query.is_some()
    }

    /// Retrieve the query stored in the PSSM
    pub fn get_query(&self) -> Option<&CSeq_entry> {
        self.pssm.query.as_ref()
    }
}
