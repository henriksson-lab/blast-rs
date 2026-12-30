//! objects/general/Object_id
use super::{CObject_id, CObject_id_E_Choice};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{CTempString, NStr};
use crate::corelib::string;
use crate::serial::{CInvalidChoiceSelection, CSerialException};
use crate::{NCBI_THROW, STR};
use CObject_id_E_Choice::*;

impl CObject_id {
    pub fn get_id(&self) -> Result<i32, CException> {
        match self {
            CObject_id::e_Id(id) => Ok(*id),
            _ => self.x_throw_invalid_selection("Id"),
        }
    }

    pub fn get_str(&self) -> Result<&string, CException> {
        match self {
            CObject_id::e_Str(str) => Ok(str),
            _ => self.x_throw_invalid_selection("Str"),
        }
    }

    fn x_throw_invalid_selection<T>(&self, wanted: &str) -> Result<T, CException> {
        NCBI_THROW!(
            CInvalidChoiceSelection,
            eFail,
            STR!("CObject_id::Get", wanted, "(): Invalid choice selection: NCBI-General::Object-id.", self.which().selection_name())
        )
    }

    /// match for identity
    pub fn r#match(&self, oid2: &CObject_id) -> bool {
        self.compare(oid2) == 0
    }

    pub fn set_as_matching_to(&mut self, oid2: &CObject_id) -> bool {
        match oid2 {
            CObject_id::e_Id(id) => {
                *self = CObject_id::e_Str(id.to_string().into_bytes());
                true
            }
            CObject_id::e_Str(str) => {
                // try to treat the string as a valid integer the same way as SetStrOrId() does
                let id = NStr::string_to_non_negative_int(str);
                // leading zeros and + aren't allowed
                if id > 0 && str[0] != b'0' && str[0] != b'+' {
                    // valid positive integer
                    *self = CObject_id::e_Id(id);
                    return true;
                }
                // string can not be converted to a positive integer.
                false
            }
            CObject_id::e_not_set => false,
        }
    }

    /// `GetIdType(TId8& value)`
    pub fn get_id_type(&self) -> (CObject_id_E_Choice, i64) {
        match self {
            CObject_id::e_Id(id) => (e_Id, *id as i64),
            CObject_id::e_Str(str) => {
                // try to treat the string as a valid integer the same way as SetStrOrId() does
                // but also allowing any Int8 values
                let Ok(value) = NStr::string_to_int8(str, 0, 10) else {
                    // not convertible to integer
                    return (e_Str, 0);
                };
                if value == 0 {
                    // leading zeroes are not allowed; else valid zero as a string
                    return (if str.len() != 1 { e_Str } else { e_Id }, 0);
                }
                if value > 0 {
                    // redundant '+' or leading zeroes are not allowed
                    if str[0] == b'0' || str[0] == b'+' {
                        return (e_Str, 0);
                    }
                } else if str[1] == b'0' {
                    // leading zeroes are not allowed
                    return (e_Str, 0);
                }
                // valid non-zero value as a string
                (e_Id, value)
            }
            CObject_id::e_not_set => (e_not_set, 0),
        }
    }

    pub fn compare(&self, oid2: &CObject_id) -> i32 {
        let (r#type, value) = self.get_id_type();
        let (type2, value2) = oid2.get_id_type();
        let diff = r#type as i32 - type2 as i32;
        if diff != 0 {
            return diff;
        }
        match (self, oid2) {
            _ if r#type == e_Id => value.cmp(&value2) as i32,
            (CObject_id::e_Str(a), CObject_id::e_Str(b)) => NStr::compare_nocase(a, b),
            _ => 0,
        }
    }

    pub fn get_id8(&self) -> Result<i64, CException> {
        match self.get_id_type() {
            (e_Id, value) => Ok(value),
            _ => crate::NCBI_THROW!(CSerialException, eInvalidData, "CObject_id doesn't have Int8 value"),
        }
    }

    pub fn from_id8(value: i64) -> CObject_id {
        match i32::try_from(value) {
            // fits in id
            Ok(id) => CObject_id::e_Id(id),
            Err(_) => CObject_id::e_Str(value.to_string().into_bytes()),
        }
    }

    /// `SetStrOrId()`
    pub fn from_str_or_id(str: CTempString) -> CObject_id {
        if matches!(str.first(), Some(b'1'..=b'9')) {
            let id = NStr::string_to_non_negative_int(str);
            if id > 0 {
                // converted to a positive integer
                return CObject_id::e_Id(id);
            }
        }
        CObject_id::e_Str(str.to_vec())
    }

    /// format contents into a stream
    pub fn as_string(&self, s: &mut string) {
        match self {
            CObject_id::e_Id(id) => s.extend_from_slice(id.to_string().as_bytes()),
            CObject_id::e_Str(str) => s.extend_from_slice(str), // no Upcase() on output as per Ostell 7/2001 - Karl
            CObject_id::e_not_set => {}
        }
    }
}
