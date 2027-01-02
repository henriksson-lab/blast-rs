//! objtools/data_loaders/genbank/reader_snp: takes the variations out of the annotations of an entry into tables.
//!
//! The original does this while it reads the entry. Left out: writing and reading of the tables, which are only for the cache,
//! and the statistics.
use crate::corelib::ncbi_param::get_param_bool;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::objmgr::snp_annot_info::*;
use std::sync::Arc;

pub struct CSeq_annot_SNP_Info_Reader;

impl CSeq_annot_SNP_Info_Reader {
    /// `Parse`. The entry may be moved after this, but its annotations may not be changed.
    pub fn parse(entry: &mut CSeq_entry) -> Result<CTSE_SetObjectInfo, CException> {
        let mut set_info = CTSE_SetObjectInfo::new();
        // `CProcessor::TrySNPTable`
        if get_param_bool("GENBANK", "SNP_TABLE", "GENBANK_SNP_TABLE", true)? {
            Self::x_parse_entry(entry, &mut set_info);
        }
        Ok(set_info)
    }

    fn x_parse_entry(entry: &mut CSeq_entry, set_info: &mut CTSE_SetObjectInfo) {
        match entry {
            CSeq_entry::e_Seq(seq) => seq.annot.iter_mut().flatten().for_each(|x| Self::x_parse_annot(x, set_info)),
            CSeq_entry::e_Set(set) => {
                set.seq_set.iter_mut().for_each(|x| Self::x_parse_entry(x, set_info));
                set.annot.iter_mut().flatten().for_each(|x| Self::x_parse_annot(x, set_info));
            }
            CSeq_entry::e_not_set => {}
        }
    }

    /// `CSNP_Ftable_hook`, `CSNP_Seq_feat_hook`
    fn x_parse_annot(annot: &mut CSeq_annot, set_info: &mut CTSE_SetObjectInfo) {
        let CSeq_annot_C_Data::e_Ftable(ftable) = &mut annot.data else { return };
        let mut snp_info = CSeq_annot_SNP_Info::default();
        ftable.retain(|feat| snp_info.add_seq_feat(feat) != ESNP_Type::eSNP_Simple);
        snp_info.x_finish_parsing();
        if !snp_info.empty() {
            set_info.insert(SAnnotPtr::new(annot), Arc::new(snp_info));
        }
    }
}
