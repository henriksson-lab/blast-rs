//! algo/blast/api/seqinfosrc_seqdb: information about the sequences of a BLAST database.
use super::blast_aux_priv::create_whole_seq_loc_from_ids;
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, TSequenceRanges};
use ncbi_toolkit::util::range::TSeqRange;
use std::sync::Arc;
use std::sync::atomic::{AtomicI32, Ordering::Relaxed};

/// Implementation of the IBlastSeqInfoSrc interface to encapsulate retrieval of sequence identifiers and lengths from a BLAST database.
pub struct CSeqDbSeqInfoSrc {
    /// BLAST database object
    pub(super) m_iSeqDb: Arc<CSeqDB>,
    /// filtering algorithm ID used in search
    m_FilteringAlgoId: AtomicI32,
}

impl CSeqDbSeqInfoSrc {
    /// Constructor from a BLAST database name
    pub fn from_name(dbname: &string, is_protein: bool) -> Result<Self, CException> {
        Ok(Self::new(Arc::new(CSeqDB::new(dbname, if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?)))
    }

    /// Constructor from an existing CSeqDB object
    pub fn new(seqdb: Arc<CSeqDB>) -> Self {
        CSeqDbSeqInfoSrc { m_iSeqDb: seqdb, m_FilteringAlgoId: AtomicI32::new(-1) }
    }

    /// Sets the filtering algorithm ID used in the search
    pub fn set_filtering_algorithm_id(&self, algo_id: i32) {
        self.m_FilteringAlgoId.store(algo_id, Relaxed);
    }
}

impl IBlastSeqInfoSrc for CSeqDbSeqInfoSrc {
    fn get_id(&self, index: u32) -> Result<Vec<CSeq_id>, CException> {
        self.m_iSeqDb.get_seq_ids(index as i32)
    }

    fn get_seq_loc(&self, index: u32) -> Result<Arc<CSeq_loc>, CException> {
        create_whole_seq_loc_from_ids(&self.get_id(index)?)
    }

    fn get_length(&self, index: u32) -> Result<u32, CException> {
        self.m_iSeqDb.get_seq_length(index as i32).map(|x| x as u32)
    }

    fn size(&self) -> Result<usize, CException> {
        Ok(self.m_iSeqDb.get_num_oids() as usize)
    }

    fn has_gi_list(&self) -> bool {
        self.m_iSeqDb.get_gi_list().is_some()
    }

    fn get_masks(&self, index: u32, target: &TSeqRange, retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        if self.m_FilteringAlgoId.load(Relaxed) == -1 || *target == TSeqRange::get_empty() {
            return Ok(false);
        }
        self.get_masks_ranges(index, std::slice::from_ref(target), retval)
    }

    fn get_masks_ranges(&self, index: u32, target: &[TSeqRange], retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        let algo_id = self.m_FilteringAlgoId.load(Relaxed);
        if algo_id == -1 || target.is_empty() {
            return Ok(false);
        }

        let ids = self.get_id(index)?;
        let id = deref(ids.first())?;

        let mut ranges = TSequenceRanges::new();
        self.m_iSeqDb.get_mask_data(index as i32, algo_id, &mut ranges)?;
        for itr in ranges.iter() {
            let range = TSeqRange::open(itr.first, itr.second);
            if target.iter().any(|t| *t != TSeqRange::get_empty() && t.intersecting_with(&range)) {
                retval.push(CSeqLocInfo::new(CSeq_interval::new(id, itr.first, itr.second.wrapping_sub(1), eNa_strand_unknown), eFrameNotSet)?);
            }
        }

        Ok(!retval.is_empty())
    }

    fn can_return_partial_sequence(&self) -> bool {
        false
    }
}
