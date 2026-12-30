//! algo/blast/api/subj_ranges_set: ranges of the subject sequences that the traceback stage needs.
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use std::collections::{BTreeMap, BTreeSet};

/// `CSeqDB::TRangeList`
pub type TRangeList = BTreeSet<(i32, i32)>;

/// Set of ranges of subject sequence offsets which are needed during traceback.
#[derive(Default)]
pub struct CSubjectRanges {
    /// Set of query OIDs using this subject.
    m_QueryOIDs: BTreeSet<i32>,
    /// Set of ranges needed for subject.
    m_Offsets: TRangeList,
}

impl CSubjectRanges {
    /// Add and merge ranges. Ranges that are at most `min_gap` apart become one.
    pub fn add_range(&mut self, query_oid: i32, mut begin: i32, mut end: i32, min_gap: i32) {
        self.m_QueryOIDs.insert(query_oid);

        let mut range = (begin, end);
        let range2 = (end + 1, end + 2); // first 'uninteresting' range.

        // Each absorbed range makes this one larger, so the others are looked at again.
        'recompute: loop {
            let lhs = self.m_Offsets.range(..range).next_back();
            for &r in lhs.into_iter().chain(self.m_Offsets.range(range..=range2)) {
                if r.0 <= end + min_gap && r.1 >= begin - min_gap {
                    if r.0 <= begin && r.1 >= end {
                        // The existing range covers the new one.
                        return;
                    }

                    Self::x_absorb(&r, &mut range);
                    self.m_Offsets.remove(&r);

                    begin = range.0;
                    end = range.1;
                    continue 'recompute;
                }
            }
            break;
        }

        self.m_Offsets.insert(range);
    }

    /// Returns true if two or more query OIDs use this subject.
    pub fn is_used_by_multiple_queries(&self) -> bool {
        self.m_QueryOIDs.len() > 1
    }

    /// Get list of ranges (begin/end pairs)
    pub fn get_ranges(&self) -> &TRangeList {
        &self.m_Offsets
    }

    /// Combine two ranges
    fn x_absorb(src: &(i32, i32), dest: &mut (i32, i32)) {
        dest.0 = dest.0.min(src.0);
        dest.1 = dest.1.max(src.1);
    }
}

/// Set of ranges of subject sequence offsets which are needed during traceback.
pub struct CSubjectRangesSet {
    /// Set of ranges and queries for each subject.
    m_SubjRanges: BTreeMap<i32, CSubjectRanges>,
    /// Amount to expand each range on both sides.
    m_ExpandHSP: i32,
    /// Merge ranges with gaps of this size or less.
    m_MinGap: i32,
}

impl CSubjectRangesSet {
    /// Amount by which to expand each HSP range on either side.
    pub const kHspExpandSize: i32 = 1024;
    /// If the gap between HSPs is not greater than this, they're merged.
    pub const kMinGap: i32 = 1024;

    pub fn new(expand_hsp: i32, min_gap: i32) -> Self {
        CSubjectRangesSet { m_SubjRanges: BTreeMap::new(), m_ExpandHSP: expand_hsp, m_MinGap: min_gap }
    }

    /// Add new offset range for subject HSP.
    pub fn add_range(&mut self, q_oid: i32, s_oid: i32, mut begin: i32, mut end: i32) {
        let r = self.m_SubjRanges.entry(s_oid).or_default();

        if self.m_ExpandHSP != 0 {
            // `x_ExpandHspRange`
            begin = if begin > self.m_ExpandHSP { begin - self.m_ExpandHSP } else { 0 };
            end += self.m_ExpandHSP;
        }

        r.add_range(q_oid, begin, end, self.m_MinGap);
    }

    /// Remove a given subject OID from the set.
    pub fn remove_subject(&mut self, s_oid: i32) {
        self.m_SubjRanges.remove(&s_oid);
    }

    /// Apply existing ranges to a database.
    pub fn apply_ranges(&self, seqdb: &CSeqDB) -> Result<(), CException> {
        const kKeepExistingRanges: bool = true;

        for (subject_oid, subj_list) in &self.m_SubjRanges {
            let cache_data = subj_list.is_used_by_multiple_queries();
            seqdb.set_offset_ranges(*subject_oid, subj_list.get_ranges(), kKeepExistingRanges, cache_data)?;
        }
        Ok(())
    }
}

impl Default for CSubjectRangesSet {
    fn default() -> Self {
        Self::new(Self::kHspExpandSize, Self::kMinGap)
    }
}
