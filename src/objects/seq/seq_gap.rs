//! objects/seq/Seq_gap: the names of the types of gaps.
//!
//! Left out, as BLAST never calls them: `ChangeType` and the methods that set linkage.
use super::*;
use crate::corelib::string;

/// `CanonicalizeString`: lower case, with `-` for spaces and underscores
pub fn canonicalize_string(s_value: &[u8]) -> string {
    s_value
        .iter()
        .map(|&ch| match ch {
            b' ' | b'_' => b'-',
            _ => ch.to_ascii_lowercase(),
        })
        .collect()
}

/// This expresses how a gap type may be linked.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ELinkEvid {
    /// only the "unspecified" linkage-evidence is allowed
    eLinkEvid_UnspecifiedOnly,
    /// no linkage-evidence is allowed
    eLinkEvid_Forbidden,
    /// any linkage-evidence is allowed, and at least one is required
    eLinkEvid_Required,
}
use ELinkEvid::*;

pub struct SGapTypeInfo {
    pub m_eType: CSeq_gap_EType,
    /// This indicates what linkage-evidences are compatible with this gap-type
    pub m_eLinkEvid: ELinkEvid,
}

const fn info(m_eType: CSeq_gap_EType, m_eLinkEvid: ELinkEvid) -> SGapTypeInfo {
    SGapTypeInfo { m_eType, m_eLinkEvid }
}

static sc_gap_type_map: [(&str, SGapTypeInfo); 10] = [
    ("between-scaffolds", info(CSeq_gap::eType_contig, eLinkEvid_Required)),
    ("centromere", info(CSeq_gap::eType_centromere, eLinkEvid_Forbidden)),
    ("contamination", info(CSeq_gap::eType_contamination, eLinkEvid_Required)),
    ("heterochromatin", info(CSeq_gap::eType_heterochromatin, eLinkEvid_Forbidden)),
    ("repeat-between-scaffolds", info(CSeq_gap::eType_repeat, eLinkEvid_Forbidden)),
    ("repeat-within-scaffold", info(CSeq_gap::eType_repeat, eLinkEvid_Required)),
    ("short-arm", info(CSeq_gap::eType_short_arm, eLinkEvid_Forbidden)),
    ("telomere", info(CSeq_gap::eType_telomere, eLinkEvid_Forbidden)),
    ("unknown", info(CSeq_gap::eType_unknown, eLinkEvid_UnspecifiedOnly)),
    ("within-scaffold", info(CSeq_gap::eType_scaffold, eLinkEvid_Forbidden)),
];

impl CSeq_gap {
    /// From a gap-type string, get the SGapTypeInfo
    pub fn name_to_gap_type_info(s_name: &[u8]) -> Option<&'static SGapTypeInfo> {
        let name = canonicalize_string(s_name);
        Self::get_name_to_gap_type_info_map().iter().find(|(n, _)| n.as_bytes() == name).map(|(_, i)| i)
    }

    /// This is only needed if you want to iterate over the map.
    pub fn get_name_to_gap_type_info_map() -> &'static [(&'static str, SGapTypeInfo)] {
        &sc_gap_type_map
    }
}
