//! objmgr/annot_type_index: numbers for the types of annotations, with the feature subtypes of a type side by side.
use crate::objects::*;
use std::ops::Range;
use std::sync::LazyLock;

type TFeatType = CSeqFeatData_E_Choice;

const kAnnotIndex_Ftable: usize = 3;
const kFeatSubtype_size: usize = CSeqFeatData::eSubtype_max as usize + 1;

/// All ranges are in format [x, y)
pub type TIndexRange = Range<usize>;

/// Types in order of their numbers, with the first index of each
struct STables {
    m_FeatTypeIndexRange: Vec<(TFeatType, TIndexRange)>,
    m_FeatSubtypeIndex: [usize; kFeatSubtype_size],
    m_IndexSubtype: Vec<CSeqFeatData_ESubtype>,
}

/// `x_InitIndexTables`
static sm_Tables: LazyLock<STables> = LazyLock::new(|| {
    use CSeqFeatData_E_Choice::*;
    let types = [
        e_not_set, e_Gene, e_Org, e_Cdregion, e_Prot, e_Rna, e_Pub, e_Seq, e_Imp, e_Region, e_Comment, e_Bond, e_Site, e_Rsite, e_User, e_Txinit, e_Num,
        e_Psec_str, e_Non_std_residue, e_Het, e_Biosrc, e_Clone, e_Variation,
    ];
    let mut ret = STables { m_FeatTypeIndexRange: vec![], m_FeatSubtypeIndex: [0; kFeatSubtype_size], m_IndexSubtype: vec![CSeqFeatData::eSubtype_bad; kAnnotIndex_Ftable] };
    for type_ in types {
        let first = ret.m_IndexSubtype.len();
        for subtype in 0..kFeatSubtype_size {
            let t = CSeqFeatData::get_type_from_subtype(subtype as CSeqFeatData_ESubtype);
            if t == type_ && (t != e_not_set || subtype == CSeqFeatData::eSubtype_bad as usize) {
                ret.m_FeatSubtypeIndex[subtype] = ret.m_IndexSubtype.len();
                ret.m_IndexSubtype.push(subtype as CSeqFeatData_ESubtype);
            }
        }
        ret.m_FeatTypeIndexRange.push((type_, first..ret.m_IndexSubtype.len()));
    }
    // all features
    ret.m_FeatTypeIndexRange[0].1.end = ret.m_IndexSubtype.len();
    ret
});

pub struct CAnnotType_Index;

impl CAnnotType_Index {
    /// Number of types
    pub fn size() -> usize {
        sm_Tables.m_IndexSubtype.len()
    }

    pub fn get_feat_type_range(type_: TFeatType) -> TIndexRange {
        sm_Tables.m_FeatTypeIndexRange.iter().find(|x| x.0 == type_).map_or(0..0, |x| x.1.clone())
    }

    /// 0 for `eSubtype_any`
    pub fn get_subtype_index(subtype: CSeqFeatData_ESubtype) -> usize {
        sm_Tables.m_FeatSubtypeIndex.get(subtype as usize).copied().unwrap_or(0)
    }

    pub fn get_subtype_for_index(index: usize) -> CSeqFeatData_ESubtype {
        sm_Tables.m_IndexSubtype.get(index).copied().unwrap_or(CSeqFeatData::eSubtype_bad)
    }

    /// `GetIndexRange(sel)`, for features
    pub fn get_index_range(type_: TFeatType, subtype: CSeqFeatData_ESubtype) -> TIndexRange {
        if subtype != CSeqFeatData::eSubtype_any {
            let first = Self::get_subtype_index(subtype);
            return if first != 0 { first..first + 1 } else { 0..0 };
        }
        // e_not_set: GetAnnotTypeRange(e_Ftable)
        Self::get_feat_type_range(type_)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indexes() {
        let all = CAnnotType_Index::get_feat_type_range(CSeqFeatData_E_Choice::e_not_set);
        assert_eq!(all, kAnnotIndex_Ftable..CAnnotType_Index::size());
        assert_eq!(CAnnotType_Index::get_subtype_index(CSeqFeatData::eSubtype_bad), kAnnotIndex_Ftable);
        assert_eq!(CAnnotType_Index::get_subtype_index(CSeqFeatData::eSubtype_any), 0);
        for index in all {
            let subtype = CAnnotType_Index::get_subtype_for_index(index);
            assert_eq!(CAnnotType_Index::get_subtype_index(subtype), index);
            if subtype != CSeqFeatData::eSubtype_bad {
                assert!(CAnnotType_Index::get_feat_type_range(CSeqFeatData::get_type_from_subtype(subtype)).contains(&index));
            }
        }
    }
}
