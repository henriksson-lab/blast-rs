//! objmgr/seq_table_setters, seq_table_setter: how the value of a table's column is put into a feature or a location.
use super::objmgr_exception::CAnnotException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::*;
use crate::serial::CSerialObject;
use crate::serial::objectinfo::EPrimitiveValue;
use crate::objtools::align_format::align_format_util::snprintf_double;
use crate::{NCBI_THROW, STR};
use EPrimitiveValue::*;

pub enum CSeqTableSetLocField {
    FuzzFromLim,
    FuzzToLim,
}

pub enum CSeqTableSetFeatField {
    Comment,
    DataImpKey,
    DataRegion,
    Qual(string),
    Ext { name: string, subfields: Vec<string> },
    Dbxref(string),
    ExtType,
    /// `CSeqTableSetAnyFeatField`: any member, by its name
    Any(string),
}

fn s_incompatible<T>(what: &str, value: EPrimitiveValue) -> Result<T, CException> {
    let value = match value {
        Int4(x) => x.to_string().into_bytes(),
        Int8(x) => x.to_string().into_bytes(),
        Double(x) => snprintf_double(c"%g", x),
        String(x) => x.clone(),
        OctetString(_) => b"vector<char>".to_vec(),
    };
    NCBI_THROW!(CAnnotException, eOtherError, STR!("Incompatible ", what, " field value: ", value))
}

impl CSeqTableSetLocField {
    /// `SetInt()`, `SetInt8()`, `SetReal()`, `SetString()`
    pub fn set(&self, loc: &mut CSeq_loc, value: EPrimitiveValue) -> Result<(), CException> {
        let Int4(value) = value else { return s_incompatible("Seq-loc", value) };
        let lim = Some(CInt_fuzz::e_Lim(value));
        match (self, loc) {
            (Self::FuzzFromLim, CSeq_loc::e_Pnt(pnt)) => pnt.fuzz = lim,
            (Self::FuzzFromLim, CSeq_loc::e_Int(int)) => int.fuzz_from = lim,
            (Self::FuzzToLim, CSeq_loc::e_Int(int)) => int.fuzz_to = lim,
            _ => NCBI_THROW!(CAnnotException, eOtherError, "Incompatible fuzz field"),
        }
        Ok(())
    }
}

/// `fullname.substr(2)`
fn s_name(fullname: &[u8]) -> string {
    fullname.get(2..).unwrap_or_default().to_vec()
}

impl CSeqTableSetFeatField {
    pub fn new_ext(fullname: &[u8]) -> Result<Self, CException> {
        let mut name = s_name(fullname);
        let mut subfields = vec![];
        if name.contains(&b'.') {
            NStr::split(&name, b".", &mut subfields, 0)?;
            name = subfields.pop().unwrap_or_default();
        }
        Ok(Self::Ext { name, subfields })
    }

    pub fn new_dbxref(fullname: &[u8]) -> Self {
        Self::Dbxref(s_name(fullname))
    }

    pub fn new_qual(fullname: &[u8]) -> Self {
        Self::Qual(s_name(fullname))
    }

    /// `CSeqTableSetAnyFeatField(name)`; the original throws for a name that is not in the type, and the caller ignores that
    pub fn new_any(name: &[u8]) -> Option<Self> {
        CSeq_feat::find_object_field(name).then(|| Self::Any(name.to_vec()))
    }

    /// `x_SetField`: adds the field with this value
    fn x_set_field(feat: &mut CSeq_feat, name: &string, subfields: &[string], value: CUser_field_C_Data) {
        let mut data = &mut feat.ext.get_or_insert_default().data;
        for it in subfields {
            let found = data.iter().position(|field| matches!(&field.data, CUser_field_C_Data::e_Fields(_)) && matches!(&field.label, CObject_id::e_Str(str) if str == it));
            let pos = found.unwrap_or_else(|| {
                data.push(CUser_field { label: CObject_id::e_Str(it.clone()), data: CUser_field_C_Data::e_Fields(vec![]), ..Default::default() });
                data.len() - 1
            });
            let CUser_field_C_Data::e_Fields(next_data) = &mut data[pos].data else { unreachable!() };
            data = next_data;
        }
        data.push(CUser_field { label: CObject_id::e_Str(name.clone()), data: value, ..Default::default() });
    }

    /// `SetInt()`, `SetInt8()`, `SetReal()`, `SetString()`, `SetBytes()`
    pub fn set(&self, feat: &mut CSeq_feat, value: EPrimitiveValue) -> Result<(), CException> {
        match (self, value) {
            (Self::Comment, String(value)) => feat.comment = Some(value.clone()),
            (Self::DataImpKey, String(value)) => {
                if !matches!(feat.data, CSeqFeatData::e_Imp(_)) {
                    feat.data = CSeqFeatData::e_Imp(Default::default());
                }
                if let CSeqFeatData::e_Imp(imp) = &mut feat.data {
                    imp.key = value.clone();
                }
            }
            (Self::DataRegion, String(value)) => feat.data = CSeqFeatData::e_Region(value.clone()),
            (Self::Qual(name), String(value)) => {
                feat.qual.get_or_insert_default().push(CGb_qual { qual: name.clone(), val: value.clone(), ..Default::default() });
            }
            (Self::Ext { name, subfields }, value) => {
                let value = match value {
                    Int4(value) => CUser_field_C_Data::e_Int(value),
                    Int8(value) => CUser_field_C_Data::e_Int(value as i32),
                    Double(value) => CUser_field_C_Data::e_Real(value),
                    String(value) => CUser_field_C_Data::e_Str(value.clone()),
                    OctetString(value) => CUser_field_C_Data::e_Os(value.clone()),
                };
                Self::x_set_field(feat, name, subfields, value);
            }
            (Self::Dbxref(_) | Self::ExtType, Int4(_) | Int8(_) | String(_)) => {
                let id = match value {
                    Int4(value) => CObject_id::e_Id(value),
                    Int8(value) => CObject_id::from_id8(value),
                    String(value) => CObject_id::e_Str(value.clone()),
                    _ => unreachable!(),
                };
                if let Self::Dbxref(name) = self {
                    feat.dbxref.get_or_insert_default().push(CDbtag { db: name.clone(), tag: id, ..Default::default() });
                } else {
                    feat.ext.get_or_insert_default().type_ = id;
                }
            }
            (Self::Any(name), value) => feat.set_object_field(name, value)?,
            (_, value) => return s_incompatible("Seq-feat", value),
        }
        Ok(())
    }
}
