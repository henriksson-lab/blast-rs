//! algo/blast/api/objmgrfree_query_data: queries given as Bioseqs with their sequences.
use super::bioseq_extract_data_priv::CBlastQuerySourceBioseqSet;
use super::blast_options::CBlastOptions;
use super::blast_setup::*;
use super::core_ref::CCoreMut;
use super::query_data::*;
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_program::blast_query_is_protein;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seq::CBioseq;
use ncbi_toolkit::objects::seqloc::CSeq_loc;
use ncbi_toolkit::objects::seqset::{CBioseq_set, CSeq_entry};
use std::sync::Arc;

struct CObjMgrFree_LocalQueryData {
    base: SLocalQueryData,
    m_Options: Arc<CBlastOptions>,
    m_QuerySource: CBlastQuerySourceBioseqSet,
}

impl CObjMgrFree_LocalQueryData {
    fn new(bioseq_set: &CBioseq_set, options: &Arc<CBlastOptions>) -> Result<Self, CException> {
        let is_prot = blast_query_is_protein(options.get_program_type()) != 0;
        let source = CBlastQuerySourceBioseqSet::from_set(bioseq_set, is_prot)?;
        Ok(CObjMgrFree_LocalQueryData { base: SLocalQueryData::default(), m_Options: options.clone(), m_QuerySource: source })
    }
}

impl ILocalQueryData for CObjMgrFree_LocalQueryData {
    fn base(&self) -> &SLocalQueryData {
        &self.base
    }

    fn get_sequence_blk(&self) -> Result<*mut BLAST_SequenceBlk, CException> {
        if self.base.m_SeqBlk.get().is_null() {
            // Safety: this object owns it, and gives the pointer away after this
            let query_info = deref(unsafe { CCoreMut::new(self.get_query_info()?) })?;
            let mut messages = self.base.m_Messages.write().unwrap_or_else(|e| e.into_inner());
            let new = safe_setup_queries(&self.m_QuerySource, &self.m_Options, query_info, &mut messages)?;
            // Safety: there was none before
            unsafe { self.base.m_SeqBlk.reset(new.release()) };
        }
        Ok(self.base.m_SeqBlk.get())
    }

    fn get_query_info(&self) -> Result<*mut BlastQueryInfo, CException> {
        if self.base.m_QueryInfo.get().is_null() {
            let new = safe_setup_query_info(&self.m_QuerySource, &self.m_Options)?;
            // Safety: there was none before
            unsafe { self.base.m_QueryInfo.reset(new.release()) };
        }
        Ok(self.base.m_QueryInfo.get())
    }

    fn get_num_queries(&self) -> usize {
        self.m_QuerySource.size() as usize
    }

    fn get_seq_loc(&self, index: usize) -> Result<Arc<CSeq_loc>, CException> {
        self.m_QuerySource.get_seq_loc(index as i32)
    }

    fn get_seq_length(&self, index: usize) -> Result<usize, CException> {
        self.m_QuerySource.get_length(index as i32).map(|x| x as usize)
    }
}

/// `ConstBegin(*bioseq_set)`: the first Bioseq, also in sets inside of the set
fn s_first_bioseq(bioseq_set: &CBioseq_set) -> Option<&CBioseq> {
    bioseq_set.seq_set.iter().find_map(|entry| match entry {
        CSeq_entry::e_Seq(bs) => Some(bs),
        CSeq_entry::e_Set(set) => s_first_bioseq(set),
        CSeq_entry::e_not_set => None,
    })
}

/// Seq-locs of the Bioseqs in the set
fn s_const_bioseq_set_to_seq_locs(bioseq_set: &CBioseq_set) -> Result<TSeqLocs, CException> {
    let is_aa = deref(s_first_bioseq(bioseq_set))?.inst.is_aa();
    let query_source = CBlastQuerySourceBioseqSet::from_set(bioseq_set, is_aa)?;
    (0..query_source.size()).map(|i| query_source.get_seq_loc(i as i32)).collect()
}

struct CObjMgrFree_RemoteQueryData {
    m_ClientBioseqSet: Arc<CBioseq_set>,
}

impl IRemoteQueryData for CObjMgrFree_RemoteQueryData {
    fn get_bioseq_set(&self) -> Result<Arc<CBioseq_set>, CException> {
        Ok(self.m_ClientBioseqSet.clone())
    }

    fn get_seq_locs(&self) -> Result<TSeqLocs, CException> {
        s_const_bioseq_set_to_seq_locs(&self.m_ClientBioseqSet)
    }
}

/// Returns a set that contains the Bioseq
pub fn x_bioseq_set_from_bioseq(bioseq: &CBioseq) -> CBioseq_set {
    CBioseq_set { seq_set: vec![CSeq_entry::e_Seq(bioseq.clone().into())], ..Default::default() }
}

/// NCBI C++ Object Manager free implementation of IQueryFactory
pub struct CObjMgrFree_QueryFactory {
    base: SQueryFactory,
    m_Bioseqs: Arc<CBioseq_set>,
}

impl CObjMgrFree_QueryFactory {
    pub fn from_bioseq(b: &CBioseq) -> Self {
        Self::from_set(Arc::new(x_bioseq_set_from_bioseq(b)))
    }

    pub fn from_set(b: Arc<CBioseq_set>) -> Self {
        CObjMgrFree_QueryFactory { base: SQueryFactory::default(), m_Bioseqs: b }
    }
}

impl IQueryFactory for CObjMgrFree_QueryFactory {
    fn base(&self) -> &SQueryFactory {
        &self.base
    }

    fn x_make_local_query_data(&self, opts: &Arc<CBlastOptions>) -> Result<Arc<dyn ILocalQueryData>, CException> {
        Ok(Arc::new(CObjMgrFree_LocalQueryData::new(&self.m_Bioseqs, opts)?))
    }

    fn x_make_remote_query_data(&self) -> Result<Arc<dyn IRemoteQueryData>, CException> {
        Ok(Arc::new(CObjMgrFree_RemoteQueryData { m_ClientBioseqSet: self.m_Bioseqs.clone() }))
    }
}
