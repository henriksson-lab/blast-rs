//! objtools/blast/seqdb_writer/criteria: tests by which a sequence gets membership bits.
use crate::corelib::string;
use crate::objects::{CBlast_def_line, TGi};
use std::collections::BTreeMap;
use std::sync::LazyLock;

/// Structure describing a record in the "dump" files
#[derive(Clone, Default)]
pub struct SDIRecord {
    /// ordinal id
    pub oid: i32,
    pub gi: TGi,
    pub taxid: i32,
    pub owner: i32,
    pub div: string,
    pub len: i32,
    pub hash: i32,
    pub sat_key: i32,
    pub acc: string,
    /// Seq_inst mol
    pub mol: i32,
}

/// `ICriteria::EMembershipBit`. This value is 1-indexed!
pub type EMembershipBit = i32;
/// Unassigned
pub const eUNASSIGNED: EMembershipBit = -1;
/// Do not use, bits are 1-indexed
pub const eDO_NOT_USE: EMembershipBit = 0;
pub const eSWISSPROT: EMembershipBit = 1;
pub const ePDB: EMembershipBit = 2;
pub const eREFSEQ: EMembershipBit = 3;

/// The base of all criteria.
pub trait ICriteria: Sync {
    /// Whether the record meets the criteria.
    fn is(&self, ptr: &SDIRecord) -> bool;
    /// The label associated with this criteria.
    fn get_label(&self) -> &'static str;
    /// The membership bit associated with this criteria.
    fn get_membership_bit(&self) -> i32;
}

pub struct CCriteria_EST_HUMAN;
impl ICriteria for CCriteria_EST_HUMAN {
    fn is(&self, ptr: &SDIRecord) -> bool {
        ptr.taxid == 9606
    }
    fn get_label(&self) -> &'static str {
        "est_human"
    }
    fn get_membership_bit(&self) -> i32 {
        eUNASSIGNED
    }
}

pub struct CCriteria_EST_MOUSE;
impl ICriteria for CCriteria_EST_MOUSE {
    fn is(&self, ptr: &SDIRecord) -> bool {
        let taxid = ptr.taxid;
        taxid == 10090 || taxid == 10091 || taxid == 10092 || taxid == 35531 || taxid == 80274 || taxid == 57486
    }
    fn get_label(&self) -> &'static str {
        "est_mouse"
    }
    fn get_membership_bit(&self) -> i32 {
        eUNASSIGNED
    }
}

pub struct CCriteria_EST_OTHERS;
impl ICriteria for CCriteria_EST_OTHERS {
    fn is(&self, ptr: &SDIRecord) -> bool {
        !(CCriteria_EST_HUMAN.is(ptr) || CCriteria_EST_MOUSE.is(ptr))
    }
    fn get_label(&self) -> &'static str {
        "est_others"
    }
    fn get_membership_bit(&self) -> i32 {
        eUNASSIGNED
    }
}

pub struct CCriteria_SWISSPROT;
impl ICriteria for CCriteria_SWISSPROT {
    fn is(&self, ptr: &SDIRecord) -> bool {
        ptr.owner == 6
    }
    fn get_label(&self) -> &'static str {
        "swissprot"
    }
    fn get_membership_bit(&self) -> i32 {
        eSWISSPROT
    }
}

pub struct CCriteria_PDB;
impl ICriteria for CCriteria_PDB {
    fn is(&self, ptr: &SDIRecord) -> bool {
        ptr.owner == 10
    }
    fn get_label(&self) -> &'static str {
        "pdb"
    }
    fn get_membership_bit(&self) -> i32 {
        ePDB
    }
}

pub struct CCriteria_REFSEQ;
impl ICriteria for CCriteria_REFSEQ {
    fn is(&self, ptr: &SDIRecord) -> bool {
        const kMinAccessionLength: usize = 9;
        let accession = &ptr.acc;

        accession.len() >= kMinAccessionLength && accession[0].is_ascii_alphabetic() && accession[1].is_ascii_alphabetic() && accession[2] == b'_'
    }
    fn get_label(&self) -> &'static str {
        "refseq"
    }
    fn get_membership_bit(&self) -> i32 {
        eREFSEQ
    }
}

pub struct CCriteria_REFSEQ_RNA;
impl ICriteria for CCriteria_REFSEQ_RNA {
    fn is(&self, ptr: &SDIRecord) -> bool {
        const Seq_mol_rna: i32 = 2;
        CCriteria_REFSEQ.is(ptr) && ptr.mol == Seq_mol_rna
    }
    fn get_label(&self) -> &'static str {
        "refseq_rna"
    }
    fn get_membership_bit(&self) -> i32 {
        eREFSEQ
    }
}

pub struct CCriteria_REFSEQ_GENOMIC;
impl ICriteria for CCriteria_REFSEQ_GENOMIC {
    fn is(&self, ptr: &SDIRecord) -> bool {
        CCriteria_REFSEQ.is(ptr) && !CCriteria_REFSEQ_RNA.is(ptr)
    }
    fn get_label(&self) -> &'static str {
        "refseq_genomic"
    }
    fn get_membership_bit(&self) -> i32 {
        eREFSEQ
    }
}

/// Criteria by label. The labels are kept in lower case, as `PNocase` of the original ignores case.
pub type TCriteriaMap = BTreeMap<string, &'static dyn ICriteria>;

/// All defined criteria
fn get_available_criteria() -> &'static TCriteriaMap {
    static s_Available_Criteria: LazyLock<TCriteriaMap> = LazyLock::new(|| {
        let allCriteria: [&'static dyn ICriteria; 8] = [
            &CCriteria_EST_HUMAN,
            &CCriteria_EST_MOUSE,
            &CCriteria_EST_OTHERS,
            &CCriteria_PDB,
            &CCriteria_REFSEQ,
            &CCriteria_REFSEQ_GENOMIC,
            &CCriteria_REFSEQ_RNA,
            &CCriteria_SWISSPROT,
        ];
        allCriteria.into_iter().map(|crit| (crit.get_label().to_ascii_lowercase().into_bytes(), crit)).collect()
    });
    &s_Available_Criteria
}

/// A collection of criteria
#[derive(Default)]
pub struct CCriteriaSet {
    m_Crit_from_Label: TCriteriaMap,
}

impl CCriteriaSet {
    pub fn new() -> Self {
        Self::default()
    }

    /// Get the criteria with this label (ignoring case), if there is one.
    pub fn get_criteria_instance(label: &[u8]) -> Option<&'static dyn ICriteria> {
        get_available_criteria().get(&label.to_ascii_lowercase()).copied()
    }

    /// Add a criteria. False if the collection had one with its label, which is replaced.
    pub fn add_criteria(&mut self, crit: &'static dyn ICriteria) -> bool {
        let num_entries = self.m_Crit_from_Label.len();
        self.m_Crit_from_Label.insert(crit.get_label().to_ascii_lowercase().into_bytes(), crit);
        self.m_Crit_from_Label.len() > num_entries
    }

    /// Add the criteria with this label. False if there is none, or the collection had it.
    pub fn add_criteria_label(&mut self, label: &[u8]) -> bool {
        match Self::get_criteria_instance(label) {
            None => false,
            Some(crit) => self.add_criteria(crit),
        }
    }

    /// Find a criteria of this collection by its label.
    pub fn find_criteria(&self, label: &[u8]) -> Option<&'static dyn ICriteria> {
        self.m_Crit_from_Label.get(&label.to_ascii_lowercase()).copied()
    }

    pub fn get_criteria_count(&self) -> u32 {
        self.m_Crit_from_Label.len() as u32
    }

    pub fn get_criteria_map(&self) -> &TCriteriaMap {
        &self.m_Crit_from_Label
    }
}

/// The membership bits of a record.
pub fn criteria_set_calculate_memberships(direcord: &SDIRecord) -> Vec<i32> {
    static critSet: LazyLock<CCriteriaSet> = LazyLock::new(|| {
        let mut r = CCriteriaSet::new();
        for label in ["swissprot", "pdb", "refseq", "refseq_rna", "refseq_genomic"] {
            let added = r.add_criteria_label(label.as_bytes());
            debug_assert!(added);
        }
        r
    });

    const MASK_WORD_SIZE: i32 = i32::BITS as i32;

    // Create list of membership bits; the list is empty if there are none.
    let mut bits_list = Vec::new();

    for crit in critSet.get_criteria_map().values() {
        if crit.is(direcord) {
            let membership_bit = crit.get_membership_bit();
            if membership_bit != eUNASSIGNED && membership_bit != eDO_NOT_USE {
                // membership bits are 1-indexed
                let bit_offset = membership_bit - 1;
                let bit_mask = 0x1 << (bit_offset % MASK_WORD_SIZE);
                let list_offset = (bit_offset / MASK_WORD_SIZE) as usize;
                if bits_list.len() <= list_offset {
                    // Add zeroes up to the word of this bit
                    bits_list.resize(list_offset, 0);
                    bits_list.push(bit_mask);
                } else {
                    bits_list[list_offset] |= bit_mask;
                }
            }
        }
    }

    bits_list
}

/// Set the membership bits of a defline from its record. Returns 0, for no error.
pub fn criteria_set_calculate_memberships_defline(direcord: &SDIRecord, defline: &mut CBlast_def_line) -> i32 {
    defline.memberships = Some(criteria_set_calculate_memberships(direcord));
    0
}

/// `criteria_unit_test.cpp`
#[cfg(test)]
mod tests {
    use super::*;

    fn rec(taxid: i32, owner: i32, acc: &str, mol: i32) -> SDIRecord {
        SDIRecord { taxid, owner, acc: acc.into(), mol, ..Default::default() }
    }

    fn check(crit: &dyn ICriteria, label: &str, bit: i32, cases: &[(SDIRecord, bool)]) {
        assert_eq!(crit.get_label(), label);
        assert_eq!(crit.get_membership_bit(), bit);
        for (r, expected) in cases {
            assert_eq!(crit.is(r), *expected);
        }
    }

    #[test]
    fn criteria_subclasses() {
        let taxid = |t, ok| (rec(t, 0, "", 0), ok);
        let owner = |o, ok| (rec(0, o, "", 0), ok);
        let acc = |a, mol, ok| (rec(0, 0, a, mol), ok);
        check(&CCriteria_EST_HUMAN, "est_human", eUNASSIGNED, &[taxid(9606, true), taxid(9605, false)]);
        check(
            &CCriteria_EST_MOUSE,
            "est_mouse",
            eUNASSIGNED,
            &[taxid(10090, true), taxid(10091, true), taxid(10092, true), taxid(35531, true), taxid(80274, true), taxid(57486, true), taxid(4000, false)],
        );
        check(&CCriteria_EST_OTHERS, "est_others", eUNASSIGNED, &[taxid(4000, true), taxid(9606, false), taxid(10090, false)]);
        check(&CCriteria_SWISSPROT, "swissprot", eSWISSPROT, &[owner(6, true), owner(7, false)]);
        check(&CCriteria_PDB, "pdb", ePDB, &[owner(10, true), owner(11, false)]);
        check(
            &CCriteria_REFSEQ,
            "refseq",
            eREFSEQ,
            &[
                acc("?B_123456", 0, false),
                acc("A?_123456", 0, false),
                acc("AB?123456", 0, false),
                acc("AB_12345", 0, false),
                acc("AB_123456", 0, true),
                acc("AB_1234567", 0, true),
            ],
        );
        check(&CCriteria_REFSEQ_RNA, "refseq_rna", eREFSEQ, &[acc("?", 2, false), acc("AB_123456", 1, false), acc("AB_123456", 2, true)]);
        check(&CCriteria_REFSEQ_GENOMIC, "refseq_genomic", eREFSEQ, &[acc("AB_123456", 2, false), acc("?", 1, false), acc("AB_123456", 1, true)]);
    }

    #[test]
    fn criteria_set() {
        let mut crit_set = CCriteriaSet::new();
        assert_eq!(crit_set.get_criteria_count(), 0);
        assert!(!crit_set.add_criteria_label(b"bogus_string"));
        assert_eq!(crit_set.get_criteria_count(), 0);

        // a valid one twice succeeds only the first time
        assert!(crit_set.add_criteria_label(b"SwissProt"));
        assert!(!crit_set.add_criteria_label(b"SwissProt"));
        assert_eq!(crit_set.get_criteria_count(), 1);

        assert!(crit_set.find_criteria(b"REFSEQ").is_none());
        assert!(crit_set.find_criteria(b"refseq").is_none());
        assert!(crit_set.add_criteria_label(b"REFSEQ"));
        assert!(crit_set.find_criteria(b"refseq").is_some());
        assert_eq!(crit_set.get_criteria_count(), 2);
        assert_eq!(crit_set.get_criteria_map().len(), 2);
    }

    #[test]
    fn calculate_memberships() {
        assert!(criteria_set_calculate_memberships(&rec(0, 4, "?", 0)).is_empty());

        let r = rec(0, 6, "CC_456789", 1);
        assert_eq!(criteria_set_calculate_memberships(&r), [1 << (eSWISSPROT - 1) | 1 << (eREFSEQ - 1)]);
        assert!(CCriteria_REFSEQ_GENOMIC.is(&r));

        let r = rec(0, 10, "CC_456789", 2);
        assert_eq!(criteria_set_calculate_memberships(&r), [1 << (ePDB - 1) | 1 << (eREFSEQ - 1)]);
        assert!(CCriteria_REFSEQ_RNA.is(&r));
    }
}
