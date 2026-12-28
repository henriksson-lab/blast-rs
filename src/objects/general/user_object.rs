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
