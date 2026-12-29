//! objects/general/User_object, User_field: named fields of a user object.
//!
//! Names can be nested, joined with a delimiter (`.` by default in the original). Left out: everything
//! else, as BLAST only looks up fields.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::CCoreException;
use crate::corelib::ncbistr::{CTempString, NStr};
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

impl CUser_object {
    /// Access a named field in this user object.
    pub fn get_field(&self, str: CTempString, delim: CTempString) -> Result<&CUser_field, CException> {
        match self.get_field_ref(str, delim)? {
            Some(r) => Ok(r),
            None => NCBI_THROW!(CCoreException, eNullPtr, STR!("Unable to find User-field ", str)),
        }
    }

    pub fn get_field_ref(&self, str: CTempString, delim: CTempString) -> Result<Option<&CUser_field>, CException> {
        let mut toks = Vec::new();
        NStr::split(str, delim, &mut toks, NStr::fSplit_Tokenize)?;
        let Some(first) = toks.first() else {
            return Ok(None);
        };
        // step 1: scan one level deep for a nested object; we scan only with the first token
        let sub = toks[1..].join(delim);
        for field in &self.data {
            if !matches!(&field.label, CObject_id::e_Str(this_label) if this_label == first) {
                continue;
            }
            if sub.is_empty() {
                return Ok(Some(field));
            }
            // step 2: recurse, may be nested
            let field_ref = field.get_field_ref(&sub, delim)?;
            if field_ref.is_some() {
                return Ok(field_ref);
            }
        }
        Ok(None)
    }

    /// `AddField(label, vector<string>)`
    pub fn add_field_strs(&mut self, label: &str, value: &[string]) -> &mut Self {
        self.data.push(CUser_field { label: CObject_id::e_Str(label.into()), num: Some(value.len() as i32), data: CUser_field_C_Data::e_Strs(value.to_vec()) });
        self
    }

    /// `AddField(label, int)`
    pub fn add_field_int(&mut self, label: &[u8], value: i32) -> &mut Self {
        self.data.push(CUser_field { label: CObject_id::e_Str(label.into()), num: None, data: CUser_field_C_Data::e_Int(value) });
        self
    }

    /// `AddField(label, string)`
    pub fn add_field_str(&mut self, label: &[u8], value: &[u8]) -> &mut Self {
        self.data.push(CUser_field { label: CObject_id::e_Str(label.into()), num: None, data: CUser_field_C_Data::e_Str(value.into()) });
        self
    }

    /// `AddField(label, bool)`
    pub fn add_field_bool(&mut self, label: &[u8], value: bool) -> &mut Self {
        self.data.push(CUser_field { label: CObject_id::e_Str(label.into()), num: None, data: CUser_field_C_Data::e_Bool(value) });
        self
    }

    /// `x_IsUnverifiedType`, `x_IsUnreviewedType`: the type is `object_type` and there is a field "Type" with this value
    fn x_is_type(&self, object_type: &[u8], val: &[u8]) -> bool {
        matches!(&self.type_, CObject_id::e_Str(label) if NStr::equal_nocase(label, object_type))
            && self.data.iter().any(|field| matches!((&field.label, &field.data), (CObject_id::e_Str(label), CUser_field_C_Data::e_Str(data)) if label == b"Type" && data == val))
    }

    pub fn is_unverified(&self) -> bool {
        matches!(&self.type_, CObject_id::e_Str(label) if NStr::equal_nocase(label, b"Unverified"))
    }
    pub fn is_unverified_organism(&self) -> bool {
        self.x_is_type(b"Unverified", b"Organism")
    }
    pub fn is_unverified_feature(&self) -> bool {
        self.x_is_type(b"Unverified", b"Features")
    }
    pub fn is_unverified_misassembled(&self) -> bool {
        self.x_is_type(b"Unverified", b"Misassembled")
    }
    pub fn is_unverified_contaminant(&self) -> bool {
        self.x_is_type(b"Unverified", b"Contaminant")
    }
    pub fn is_unreviewed(&self) -> bool {
        matches!(&self.type_, CObject_id::e_Str(label) if NStr::equal_nocase(label, b"Unreviewed"))
    }
    pub fn is_unreviewed_unannotated(&self) -> bool {
        self.x_is_type(b"Unreviewed", b"Unannotated")
    }

    /// Verify that a named field exists.
    pub fn has_field(&self, str: CTempString, delim: CTempString) -> Result<bool, CException> {
        Ok(self.get_field_ref(str, delim)?.is_some())
    }
}

impl CUser_field {
    pub fn get_field_ref(&self, str: CTempString, delim: CTempString) -> Result<Option<&CUser_field>, CException> {
        let mut toks = Vec::new();
        NStr::split(str, delim, &mut toks, NStr::fSplit_Tokenize)?;

        let mut f = self;
        if !matches!(f.data, CUser_field_C_Data::e_Fields(_)) {
            let found = toks.len() == 1 && matches!(&f.label, CObject_id::e_Str(s) if *s == toks[0]);
            return Ok(found.then_some(f));
        }
        for (i, tok) in toks.iter().enumerate() {
            let last = i + 1 == toks.len();
            let mut new_f = None;
            let CUser_field_C_Data::e_Fields(fields) = &f.data else { unreachable!() };
            for field in fields {
                let same = match &field.label {
                    CObject_id::e_Str(s) => s == tok,
                    CObject_id::e_Id(id) => *id == NStr::string_to_int(tok, 0, 10)?,
                    CObject_id::e_not_set => false,
                };
                if same && (last || matches!(field.data, CUser_field_C_Data::e_Fields(_))) {
                    new_f = Some(field);
                    break;
                }
            }
            match new_f {
                Some(x) => f = x,
                None => return Ok(None),
            }
        }
        Ok(Some(f))
    }
}
