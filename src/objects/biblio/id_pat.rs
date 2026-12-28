//! objects/biblio/Id_pat
use super::{CId_pat, CId_pat_C_Id};
use crate::corelib::ncbistr::{CTempString, NStr};

impl CId_pat {
    pub fn id_match(id1: &CId_pat_C_Id, id2: &CId_pat_C_Id) -> bool {
        match (id1, id2) {
            (CId_pat_C_Id::e_Number(a), CId_pat_C_Id::e_Number(b)) => NStr::equal_nocase(a, b),
            (CId_pat_C_Id::e_App_number(a), CId_pat_C_Id::e_App_number(b)) => NStr::equal_nocase(a, b),
            _ => false,
        }
    }

    /// comparison function
    pub fn r#match(&self, idp2: &CId_pat) -> bool {
        NStr::equal_nocase(&self.country, &idp2.country) && Self::id_match(&self.id, &idp2.id)
    }

    pub fn get_some_number(&self) -> CTempString<'_> {
        match &self.id {
            CId_pat_C_Id::e_Number(n) | CId_pat_C_Id::e_App_number(n) => n,
            CId_pat_C_Id::e_not_set => b"",
        }
    }
}
