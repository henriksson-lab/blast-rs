//! serial/objectinfo, stdtypes: setting a member of an object by its name.
//!
//! The original walks through its run-time type information, here the macros in `macros.rs` generate the walk for each type.
//! Only the setting of values that `CSeqTableSetAnyObjField` needs is here.
use super::{CSerialException, CSerialObject};
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::{CObject_id, CUser_field, CUser_field_C_Data};
use std::any::Any;

/// The value for one of the functions `CPrimitiveTypeInfo::SetValue...`
#[derive(Clone, Copy)]
pub enum EPrimitiveValue<'a> {
    Int4(i32),
    Int8(i64),
    Double(f64),
    String(&'a string),
    OctetString(&'a Vec<u8>),
}

/// The first name of a path and the rest
pub fn split_field(field: &[u8]) -> (&[u8], &[u8]) {
    match field.iter().position(|x| *x == b'.') {
        Some(dot) => (&field[..dot], &field[dot + 1..]),
        None => (field, b""),
    }
}

pub fn throw_incompatible_value<T>() -> Result<T, CException> {
    NCBI_THROW!(CSerialException, eInvalidData, "incompatible value")
}

/// The path ends at a class or choice: numbers are ignored
pub fn set_class_value(value: EPrimitiveValue) -> Result<(), CException> {
    match value {
        EPrimitiveValue::Int4(_) | EPrimitiveValue::Int8(_) => Ok(()),
        // CheckTypeFamily
        _ => NCBI_THROW!(CSerialException, eInvalidData, "wrong type family"),
    }
}

/// `m_SetUserField`: any other name in a User-field is a label
pub fn has_user_fields<T: CSerialObject>() -> bool {
    T::NAME == "User-field" && T::MODULE == "NCBI-General"
}

pub fn set_user_field<T: CSerialObject + 'static>(obj: &mut T, name: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
    if name.is_empty() {
        return set_class_value(value);
    }
    let Some(field) = (obj as &mut dyn Any).downcast_mut::<CUser_field>() else {
        NCBI_THROW!(CSerialException, eInvalidData, "wrong type family");
    };
    field.label = CObject_id::e_Str(name.to_vec());
    field.data = match value {
        EPrimitiveValue::Int4(value) => CUser_field_C_Data::e_Int(value),
        EPrimitiveValue::Int8(value) => CUser_field_C_Data::e_Int(value as i32),
        EPrimitiveValue::Double(value) => CUser_field_C_Data::e_Real(value),
        EPrimitiveValue::String(value) => CUser_field_C_Data::e_Str(value.clone()),
        EPrimitiveValue::OctetString(value) => CUser_field_C_Data::e_Os(value.clone()),
    };
    Ok(())
}
