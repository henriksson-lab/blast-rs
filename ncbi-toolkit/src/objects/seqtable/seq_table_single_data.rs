//! objects/seqtable/SeqTable_single_data
use super::{CSeqTable_single_data, CSeqTableException};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::{CSeq_id, CSeq_loc};
use crate::serial::CInvalidChoiceSelection;
use crate::{NCBI_THROW, STR};
use CSeqTable_single_data::*;

macro_rules! DEFINE_GET {
    ($get:ident, $name:literal, $variant:ident, $t:ty) => {
        pub fn $get(&self) -> Result<&$t, CException> {
            match self {
                $variant(x) => Ok(x),
                _ => CInvalidChoiceSelection::throw(concat!("CSeqTable_single_data::", $name, "()"), "NCBI-SeqTable::SeqTable-single-data", self.which().selection_name()),
            }
        }
    };
}

/// `GetValue(Value&)` for the types of the original
pub trait CSingleValue: Sized {
    fn get_value(data: &CSeqTable_single_data) -> Result<Self, CException>;
}

impl CSeqTable_single_data {
    DEFINE_GET!(get_string, "GetString", e_String, string);
    DEFINE_GET!(get_bytes, "GetBytes", e_Bytes, Vec<u8>);
    DEFINE_GET!(get_id, "GetId", e_Id, CSeq_id);
    DEFINE_GET!(get_loc, "GetLoc", e_Loc, CSeq_loc);

    fn throw_overflow_error<T>(value: i64, type_name: &str) -> Result<T, CException> {
        NCBI_THROW!(CSeqTableException, eIncompatibleValueType, format!("CSeqTable_single_data::GetValue({type_name}&): value is too big for requested type: {value}"))
    }

    fn throw_conversion_error<T>(&self, type_name: &str) -> Result<T, CException> {
        NCBI_THROW!(
            CSeqTableException,
            eIncompatibleValueType,
            STR!("CSeqTable_single_data::GetValue(", type_name, "&): ", self.which().selection_name(), " value cannot be converted to requested type")
        )
    }
}

macro_rules! DEFINE_SINGLE_INT {
    ($t:ty, $type_name:literal, $cast:expr) => {
        impl CSingleValue for $t {
            fn get_value(data: &CSeqTable_single_data) -> Result<Self, CException> {
                let value = match data {
                    e_Bit(x) => *x as i64,
                    e_Int(x) => *x as i64,
                    e_Int8(x) => *x,
                    _ => return data.throw_conversion_error($type_name),
                };
                match $cast(value) {
                    Some(value) => Ok(value),
                    None => CSeqTable_single_data::throw_overflow_error(value, $type_name),
                }
            }
        }
    };
}
DEFINE_SINGLE_INT!(bool, "bool", |x| match x {
    0 => Some(false),
    1 => Some(true),
    _ => None,
});
DEFINE_SINGLE_INT!(i32, "int", |x| i32::try_from(x).ok());
DEFINE_SINGLE_INT!(i64, "Int8", Some);
