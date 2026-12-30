//! algo/blast/api/seqinfosrc_bioseq: information about subjects given as Bioseqs.
use super::bioseq_extract_data_priv::CBlastQuerySourceBioseqSet;
use super::blast_aux_priv::create_whole_seq_loc_from_ids;
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use super::blast_setup::IBlastQuerySource;
use super::objmgrfree_query_data::x_bioseq_set_from_bioseq;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seqset::CBioseq_set;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::util::range::TSeqRange;
use std::sync::Arc;

/// Implementation of the IBlastSeqInfoSrc interface to encapsulate retrieval of sequence identifiers and lengths from Bioseqs
pub struct CBioseqSeqInfoSrc {
    /// data source, this implementation just forwards calls to this object
    m_DataSource: CBlastQuerySourceBioseqSet,
}

impl CBioseqSeqInfoSrc {
    pub fn from_bioseq(bs: &CBioseq, is_prot: bool) -> Result<Self, CException> {
        Self::new(&x_bioseq_set_from_bioseq(bs), is_prot)
    }

    pub fn new(bss: &CBioseq_set, is_prot: bool) -> Result<Self, CException> {
        Ok(CBioseqSeqInfoSrc { m_DataSource: CBlastQuerySourceBioseqSet::from_set(bss, is_prot)? })
    }
}

impl IBlastSeqInfoSrc for CBioseqSeqInfoSrc {
    fn get_id(&self, index: u32) -> Result<Vec<CSeq_id>, CException> {
        Ok(vec![deref(self.m_DataSource.get_seq_loc(index as i32)?.get_id())?.clone()])
    }

    fn get_seq_loc(&self, index: u32) -> Result<Arc<CSeq_loc>, CException> {
        create_whole_seq_loc_from_ids(&self.get_id(index)?)
    }

    fn get_length(&self, index: u32) -> Result<u32, CException> {
        self.m_DataSource.get_length(index as i32)
    }

    fn size(&self) -> Result<usize, CException> {
        Ok(self.m_DataSource.size() as usize)
    }

    fn has_gi_list(&self) -> bool {
        false
    }

    fn get_masks(&self, _index: u32, _target_range: &TSeqRange, _retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        Ok(false)
    }

    fn get_masks_ranges(&self, _index: u32, _target_ranges: &[TSeqRange], _retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        Ok(false)
    }

    fn can_return_partial_sequence(&self) -> bool {
        false
    }
}
