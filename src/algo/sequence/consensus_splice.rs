//! algo/sequence/consensus_splice: the bases at the ends of an intron.
use ncbi_toolkit::corelib::ncbistr::{CTempString, NStr};

/// Consensus splice is GY..AG or AT..AC
pub fn is_consensus_splice(splice5: CTempString, splice3: CTempString) -> bool {
    (NStr::equal_nocase(splice3, b"AG") && (NStr::equal_nocase(splice5, b"GT") || NStr::equal_nocase(splice5, b"GC"))) || (NStr::equal_nocase(splice5, b"AT") && NStr::equal_nocase(splice3, b"AC"))
}

/// Strict consensus splice is GT..AG
pub fn is_strict_consensus_splice(splice5: CTempString, splice3: CTempString) -> bool {
    NStr::equal_nocase(splice5, b"GT") && NStr::equal_nocase(splice3, b"AG")
}

/// `NStr::FindNoCase(str, pattern) != NPOS`
fn s_find_no_case(str: &[u8], pattern: &[u8]) -> bool {
    str.windows(pattern.len()).any(|w| w.eq_ignore_ascii_case(pattern))
}

/// GT-{TG,GG,AT,AA} or {GA,TT,AT,GG}-AG or AT-{AT,AA}
pub fn is_known_non_consensus_splice(splice5: CTempString, splice3: CTempString) -> bool {
    (splice5.len() == 2 && s_find_no_case(b"GA TT AT GG", splice5) && NStr::equal_nocase(splice3, b"AG"))
        || (NStr::equal_nocase(splice5, b"GT") && splice3.len() == 2 && s_find_no_case(b"TG GG AT AA", splice3))
        || (NStr::equal_nocase(splice5, b"AT") && splice3.len() == 2 && s_find_no_case(b"AT AA", splice3))
}
