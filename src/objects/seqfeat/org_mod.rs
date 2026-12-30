//! objects/seqfeat/OrgMod: names of subtypes, always with the original's `eVocabulary_raw`.
//!
//! Left out, as BLAST never calls them: `IsValidSubtypeName`, the checks and repairs of vouchers and names of institutions.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::serial::CEnumeratedTypeValues;

/// The name as in the ASN.1 specification
pub(super) fn s_normalize_name(str: &[u8]) -> string {
    let mut name = NStr::truncate_spaces(str).to_ascii_lowercase();
    name.iter_mut().filter(|c| matches!(**c, b'_' | b' ')).for_each(|c| *c = b'-');
    name
}

impl COrgMod {
    /// convert subtype from string to enum.
    pub fn get_subtype_value(str: &[u8]) -> Result<COrgMod_ESubtype, CException> {
        let name = s_normalize_name(str);
        if matches!(&name[..], b"note" | b"orgmod-note" | b"note-orgmod") {
            return Ok(Self::eSubtype_other);
        }
        COrgMod_Subtype_values::find_value(&name)
    }

    /// get name for subtype; empty if there is none (`FindName(stype, true)`)
    pub fn get_subtype_name(stype: COrgMod_ESubtype) -> &'static str {
        if stype == Self::eSubtype_other { "note" } else { COrgMod_Subtype_values::find_name(stype).unwrap_or_default() }
    }
}
