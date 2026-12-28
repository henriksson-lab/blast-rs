//! objects/general/Dbtag. The tables of approved databases and web links are not used by BLAST.
use super::{CDbtag, CObject_id};
use crate::STR;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

impl CDbtag {
    /// match for identity
    pub fn r#match(&self, dbt2: &CDbtag) -> bool {
        NStr::equal_nocase(&self.db, &dbt2.db) && self.tag.r#match(&dbt2.tag)
    }

    pub fn compare(&self, dbt2: &CDbtag) -> i32 {
        match NStr::compare_nocase(&self.db, &dbt2.db) {
            0 => self.tag.compare(&dbt2.tag),
            ret => ret,
        }
    }

    pub fn get_label(&self, label: &mut string) {
        let db = &self.db;
        match &self.tag {
            CObject_id::e_Str(str) => {
                if str.len() > db.len() && str[db.len()] == b':' && NStr::equal_nocase(&str[..db.len()], db) {
                    label.extend_from_slice(str); // already prefixed; no need to re-tag
                } else {
                    label.extend_from_slice(&STR!(db, ": ", str));
                }
            }
            CObject_id::e_Id(id) => label.extend_from_slice(&STR!(db, ": ", id.to_string())),
            CObject_id::e_not_set => label.extend_from_slice(db),
        }
    }

    pub fn is_skippable(&self) -> bool {
        ["BankIt", "NCBIFILE", "TMSMART"].iter().any(|s| NStr::equal_nocase(s.as_bytes(), &self.db))
    }
}
