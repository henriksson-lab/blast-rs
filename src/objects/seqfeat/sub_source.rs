//! objects/seqfeat/SubSource: names of subtypes, always with the original's `eVocabulary_raw`, and labels.
//!
//! Left out, as BLAST never calls them: `IsValidSubtypeName`, and the checks and repairs of dates, places and other values.
use super::org_mod::s_normalize_name;
use super::*;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::serial::CEnumeratedTypeValues;

impl CSubSource {
    /// `GetLabel`
    pub fn get_label(&self, str: &mut string) {
        // Values without a name give an empty one here, too: `FindName(stype, true)` does not throw
        let type_name = if self.subtype == Self::eSubtype_other { "other" } else { Self::get_subtype_name(self.subtype) };
        str.extend(STR!("/", type_name.replace('_', "-"), "=", self.name));
        if let Some(attrib) = &self.attrib {
            str.extend(STR!(" (", attrib, ")"));
        }
    }

    /// convert subtype from string to enum.
    pub fn get_subtype_value(str: &[u8]) -> Result<CSubSource_ESubtype, CException> {
        let name = s_normalize_name(str);
        if matches!(&name[..], b"note" | b"subsource-note" | b"subsrc-note" | b"note-subsource") {
            return Ok(Self::eSubtype_other);
        }
        CSubSource_Subtype_values::find_value(&name)
    }

    /// get name for subtype; empty if there is none (`FindName(stype, true)`)
    pub fn get_subtype_name(stype: CSubSource_ESubtype) -> &'static str {
        if stype == Self::eSubtype_other { "note" } else { CSubSource_Subtype_values::find_name(stype).unwrap_or_default() }
    }
}
