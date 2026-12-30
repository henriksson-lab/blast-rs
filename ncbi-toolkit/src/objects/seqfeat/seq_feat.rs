//! objects/seqfeat/Seq_feat
//!
//! Left out, as titles don't need them: `CompareStrict`, the methods that change a feature, and those for other xrefs, qualifiers and database ids.
use super::*;
use crate::objects::seqloc::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;

static s_TypeOrder: [i32; 7] = [
    3, // e_not_set = 0,
    0, // e_Gene,
    3, // e_Org,
    2, // e_Cdregion,
    3, // e_Prot,
    1, // e_Rna,
    3, // e_Pub, and the rest
];

fn s_is_operon(fd: &CSeqFeatData) -> bool {
    matches!(fd, CSeqFeatData::e_Imp(_)) && fd.get_subtype() == CSeqFeatData::eSubtype_operon
}

fn s_get_cdregion_order(fd: &CCdregion) -> i32 {
    match fd.get_frame() {
        CCdregion::eFrame_not_set => CCdregion::eFrame_one,
        frame => frame,
    }
}

impl CSeq_feat {
    /// Return a named qualifier; empty if there is none
    pub fn get_named_qual(&self, qual_name: &[u8]) -> &[u8] {
        self.qual.iter().flatten().find(|x| x.qual == qual_name).map_or(b"", |x| &x.val)
    }

    pub fn get_type_sorting_order(r#type: CSeqFeatData_E_Choice) -> i32 {
        s_TypeOrder[(r#type as usize).min(s_TypeOrder.len() - 1)]
    }

    /// Compare relative order of this feature and another feature, ignoring feature locations. loc1 and loc2 are their
    /// mapped locations. Corresponds to SortFeatItemListByPos from the C toolkit.
    pub fn compare_non_location(&self, f2: &CSeq_feat, loc1: &CSeq_loc, loc2: &CSeq_loc) -> Result<i32, CException> {
        let data1 = &self.data;
        let data2 = &f2.data;
        let type1 = data1.which();
        let type2 = data2.which();

        // operon first
        let diff = s_is_operon(data2) as i32 - s_is_operon(data1) as i32;
        if diff != 0 {
            return Ok(diff);
        }
        if type1 != type2 {
            // order by feature type
            let diff = Self::get_type_sorting_order(type1) - Self::get_type_sorting_order(type2);
            if diff != 0 {
                return Ok(diff);
            }
        }

        // minus strand last
        let strand1 = loc1.get_strand()?;
        let strand2 = loc2.get_strand()?;
        let diff = is_reverse(strand1) as i32 - is_reverse(strand2) as i32;
        if diff != 0 {
            return Ok(diff);
        }

        let diff = loc1.compare_sub_loc(loc2, strand1);
        if diff != 0 {
            return Ok(diff);
        }

        // compare subtypes
        let diff = data1.get_subtype() as i32 - data2.get_subtype() as i32;
        if diff != 0 {
            return Ok(diff);
        }

        // type dependent comparison
        match (data1, data2) {
            // compare frames of identical CDS ranges
            (CSeqFeatData::e_Cdregion(cds1), CSeqFeatData::e_Cdregion(cds2)) => Ok(s_get_cdregion_order(cds1) - s_get_cdregion_order(cds2)),
            // compare labels of imp features
            (CSeqFeatData::e_Imp(imp1), CSeqFeatData::e_Imp(imp2)) => Ok(NStr::compare_nocase(&imp1.key, &imp2.key)),
            _ => Ok(0), // unknown
        }
    }

    fn x_get_xref_data(&self) -> impl Iterator<Item = &CSeqFeatData> {
        self.xref.iter().flatten().filter_map(|xref| xref.data.as_ref())
    }

    /// get gene (if present) from Seq-feat.xref list
    pub fn get_gene_xref(&self) -> Option<&CGene_ref> {
        self.x_get_xref_data().find_map(|data| if let CSeqFeatData::e_Gene(gene) = data { Some(gene) } else { None })
    }

    /// get protein (if present) from Seq-feat.xref list
    pub fn get_prot_xref(&self) -> Option<&CProt_ref> {
        self.x_get_xref_data().find_map(|data| if let CSeqFeatData::e_Prot(prot) = data { Some(prot) } else { None })
    }
}
