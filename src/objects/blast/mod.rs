pub mod blast_;
pub mod blastclient;
pub mod names;

pub use blast_::*;
pub use names::*;

use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seqloc::*;
use crate::serial::CInvalidChoiceSelection;
use crate::{NCBI_THROW, STR};

macro_rules! VALUE_GETTERS {
    ($($f:ident $v:ident $n:literal: $t:ty;)*) => { impl CBlast4_value {
        $(pub fn $f(&self) -> Result<&$t, CException> {
            match self {
                CBlast4_value::$v(x) => Ok(x),
                _ => NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CBlast4_value::Get", $n, "(): Invalid choice selection: NCBI-Blast4::Blast4-value.", self.which().selection_name())),
            }
        })*
    } };
}

VALUE_GETTERS! {
    get_big_integer e_Big_integer "Big_integer": i64;
    get_boolean e_Boolean "Boolean": bool;
    get_integer e_Integer "Integer": i32;
    get_integer_list e_Integer_list "Integer_list": Vec<i32>;
    get_query_mask e_Query_mask "Query_mask": CBlast4_mask;
    get_real e_Real "Real": f64;
    get_strand_type e_Strand_type "Strand_type": ENa_strand;
    get_string e_String "String": string;
}

impl CBlast4_parameters {
    pub fn get_param_by_name(&self, name: &[u8]) -> Option<&CBlast4_parameter> {
        self.iter().find(|p| p.name == name)
    }
}

impl CBlast4_queries {
    pub fn get_num_queries(&self) -> usize {
        match self {
            CBlast4_queries::e_Pssm(_) => 1,
            CBlast4_queries::e_Seq_loc_list(l) => l.len(),
            CBlast4_queries::e_Bioseq_set(s) => s.seq_set.len(),
            CBlast4_queries::e_not_set => 0,
        }
    }
}
