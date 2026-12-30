//! objects/general/Date and Date_std: comparison.
use super::{CDate, CDate_std};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ECompare {
    /// *this comes first.
    eCompare_before,
    /// They're equivalent.
    eCompare_same,
    /// *this comes second.
    eCompare_after,
    /// The comparison is ambiguous.
    eCompare_unknown,
}
use ECompare::*;

impl CDate {
    pub fn compare(&self, date: &CDate) -> ECompare {
        match (self, date) {
            (CDate::e_Std(a), CDate::e_Std(b)) => a.compare(b),
            (CDate::e_Str(a), CDate::e_Str(b)) if a == b => eCompare_same,
            _ => eCompare_unknown,
        }
    }
}

impl CDate_std {
    pub fn compare(&self, date: &CDate_std) -> ECompare {
        if self.year < date.year {
            return eCompare_before;
        } else if self.year > date.year {
            return eCompare_after;
        }

        if self.season != date.season {
            return eCompare_unknown;
        }

        for (a, b) in [
            (self.month, date.month),
            (self.day, date.day),
            (self.hour, date.hour),
            (self.minute, date.minute),
            (self.second, date.second),
        ] {
            match (a, b) {
                (None, None) => {}
                (Some(a), Some(b)) if a < b => return eCompare_before,
                (Some(a), Some(b)) if a > b => return eCompare_after,
                (Some(_), Some(_)) => {}
                _ => return eCompare_unknown,
            }
        }
        eCompare_same
    }
}
