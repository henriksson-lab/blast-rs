//! objects/seqloc/Na_strand: strands.
use super::*;

/// `EIsSetStrand`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EIsSetStrand {
    /// Check if any part has strand
    eIsSetStrand_Any,
    /// Check if all parts have strand
    eIsSetStrand_All,
}
pub use EIsSetStrand::*;

/// Used to determine the meaning of a location's Start/Stop positions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ESeqLocExtremes {
    /// 5' and 3'
    eExtreme_Biological,
    /// numerical value
    eExtreme_Positional,
}
pub use ESeqLocExtremes::*;

pub fn is_forward(s: ENa_strand) -> bool {
    s == eNa_strand_plus || s == eNa_strand_both
}

pub fn is_reverse(s: ENa_strand) -> bool {
    s == eNa_strand_minus || s == eNa_strand_both_rev
}

pub fn same_orientation(a: ENa_strand, b: ENa_strand) -> bool {
    is_reverse(a) == is_reverse(b)
}

pub fn reverse(s: ENa_strand) -> ENa_strand {
    match s {
        eNa_strand_unknown | eNa_strand_plus => eNa_strand_minus, // unknown defaults to plus
        eNa_strand_minus => eNa_strand_plus,
        eNa_strand_both => eNa_strand_both_rev,
        eNa_strand_both_rev => eNa_strand_both,
        _ => s,
    }
}
