//! algo/blast/api/objmgr_query_data: queries whose sequences come from the object manager.
use super::blast_aux_priv::packed_seq_loc_to_masked_query_regions;
use super::blast_exception::CBlastException;
use super::blast_objmgr_tools::CBlastQuerySourceOM;
use super::blast_options::CBlastOptions;
use super::blast_setup::*;
use super::core_ref::CCoreMut;
use super::query_data::*;
use super::sseqloc::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seqset::{CBioseq_set, CSeq_entry};
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use std::sync::{Arc, OnceLock};

/// Where the queries are: one of the two that the original's classes have
#[derive(Clone)]
enum EQueries {
    m_SSeqLocVector(Arc<TSeqLocVector>),
    m_QueryVector(Arc<CBlastQueryVector>),
}
use EQueries::*;

/////////////////////////////////////////////////////////////////////////////
//
// Static Functions
//
/////////////////////////////////////////////////////////////////////////////

fn s_bioseq_entry(scope: &CScope, id: &CSeq_id) -> Result<CSeq_entry, CException> {
    let handle = scope.get_bioseq_handle(id)?;
    Ok(CSeq_entry::e_Seq(deref(handle.as_ref())?.get_bioseq_core().into_owned()))
}

/// The Bioseqs that contain the queries
fn s_query_vector_to_bioseq_set(queries: &CBlastQueryVector) -> Result<CBioseq_set, CException> {
    let mut rv = CBioseq_set::default();
    for q in queries.iter() {
        rv.seq_set.push(s_bioseq_entry(q.get_scope(), deref(q.get_query_seq_loc().get_id())?)?);
    }
    Ok(rv)
}

fn s_t_seq_loc_vector_to_bioseq_set(queries: &TSeqLocVector) -> Result<CBioseq_set, CException> {
    let mut rv = CBioseq_set::default();
    for query in queries {
        let Some(id) = query.seqloc.get_id() else {
            continue;
        };
        rv.seq_set.push(s_bioseq_entry(&query.scope, id)?);
    }
    Ok(rv)
}

fn s_t_seq_loc_vector_to_t_seq_locs(queries: &TSeqLocVector) -> TSeqLocs {
    queries.iter().map(|query| query.seqloc.clone()).collect()
}

fn s_query_vector_to_t_seq_locs(queries: &CBlastQueryVector) -> TSeqLocs {
    queries.iter().map(|query| query.get_query_seq_loc().clone()).collect()
}

/////////////////////////////////////////////////////////////////////////////
//
// CObjMgr_LocalQueryData
//
/////////////////////////////////////////////////////////////////////////////

struct CObjMgr_LocalQueryData {
    base: SLocalQueryData,
    m_Options: Arc<CBlastOptions>,
    m_QuerySource: CBlastQuerySourceOM,
}

impl CObjMgr_LocalQueryData {
    fn new(queries: &EQueries, opts: &Arc<CBlastOptions>) -> Result<Self, CException> {
        let source = match queries {
            m_SSeqLocVector(queries) => CBlastQuerySourceOM::from_seq_locs_options(queries.clone(), opts.clone())?,
            m_QueryVector(qv) => CBlastQuerySourceOM::from_query_vector_options(qv.clone(), opts.clone())?,
        };
        Ok(CObjMgr_LocalQueryData { base: SLocalQueryData::default(), m_Options: opts.clone(), m_QuerySource: source })
    }
}

impl ILocalQueryData for CObjMgr_LocalQueryData {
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

/////////////////////////////////////////////////////////////////////////////
//
// CObjMgr_RemoteQueryData
//
/////////////////////////////////////////////////////////////////////////////

struct CObjMgr_RemoteQueryData {
    m_Bioseqs: OnceLock<Arc<CBioseq_set>>,
    m_Queries: EQueries,
}

impl IRemoteQueryData for CObjMgr_RemoteQueryData {
    fn get_bioseq_set(&self) -> Result<Arc<CBioseq_set>, CException> {
        if self.m_Bioseqs.get().is_none() {
            let _ = self.m_Bioseqs.set(Arc::new(match &self.m_Queries {
                m_QueryVector(queries) => s_query_vector_to_bioseq_set(queries)?,
                m_SSeqLocVector(queries) => s_t_seq_loc_vector_to_bioseq_set(queries)?,
            }));
        }
        Ok(self.m_Bioseqs.get().unwrap().clone())
    }

    fn get_seq_locs(&self) -> Result<TSeqLocs, CException> {
        Ok(match &self.m_Queries {
            m_QueryVector(queries) => s_query_vector_to_t_seq_locs(queries),
            m_SSeqLocVector(queries) => s_t_seq_loc_vector_to_t_seq_locs(queries),
        })
    }
}

/////////////////////////////////////////////////////////////////////////////
//
// CObjMgr_QueryFactory
//
/////////////////////////////////////////////////////////////////////////////

/// NCBI C++ Object Manager dependant implementation of IQueryFactory
pub struct CObjMgr_QueryFactory {
    base: SQueryFactory,
    m_Queries: EQueries,
}

impl CObjMgr_QueryFactory {
    /// Parametrized constructor. Locations of several intervals become several queries.
    pub fn new(queries: &TSeqLocVector) -> Result<Self, CException> {
        if queries.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Empty TSeqLocVector");
        }
        let mut v = TSeqLocVector::with_capacity(queries.len());
        for itr in queries {
            if let CSeq_loc::e_Packed_int(ivals) = &*itr.seqloc {
                for it in &ivals.0 {
                    v.push(SSeqLoc::with_mask(Arc::new(CSeq_loc::e_Int(it.clone())), itr.scope.clone(), itr.mask(), true));
                }
            } else {
                v.push(itr.clone());
            }
        }
        Ok(CObjMgr_QueryFactory { base: SQueryFactory::default(), m_Queries: m_SSeqLocVector(Arc::new(v)) })
    }

    /// Parametrized constructor
    pub fn from_query_vector(queries: Arc<CBlastQueryVector>) -> Result<Self, CException> {
        if queries.empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Empty CBlastQueryVector");
        }
        Ok(CObjMgr_QueryFactory { base: SQueryFactory::default(), m_Queries: m_QueryVector(queries) })
    }

    /// Retrieve the CScope objects from which the sequences will be fetched
    pub fn extract_scopes(&self) -> Vec<CScope> {
        match &self.m_Queries {
            m_SSeqLocVector(v) => v.iter().map(|itr| itr.scope.clone()).collect(),
            m_QueryVector(v) => v.iter().map(|q| q.get_scope().clone()).collect(),
        }
    }

    /// Get the sequences as a TSeqLocVector, whose elements for a query vector are new.
    pub fn get_t_seq_loc_vector(&self) -> Arc<TSeqLocVector> {
        match &self.m_Queries {
            m_SSeqLocVector(v) => v.clone(),
            m_QueryVector(v) => Arc::new(
                (0..v.size()).map(|i| SSeqLoc::with_mask(v.get_query_seq_loc(i).clone(), v.get_scope(i).clone(), v.get_masked_regions(i).convert_to_cpacked_seqint().map(|m| Arc::new(CSeq_loc::e_Packed_int(m))), true)).collect(),
            ),
        }
    }

    /// Retrieve any user specified masking locations
    pub fn extract_user_specified_masks(&self) -> Result<TSeqLocInfoVector, CException> {
        match &self.m_Queries {
            // `s_GuessProgram` of the original can't tell either, and always returns blastn.
            m_SSeqLocVector(v) => v.iter().map(|itr| packed_seq_loc_to_masked_query_regions(itr.mask().as_deref(), eBlastTypeBlastn, itr.ignore_strand_in_mask)).collect(),
            m_QueryVector(v) => Ok((0..v.size()).map(|i| v.get_masked_regions(i)).collect()),
        }
    }
}

impl IQueryFactory for CObjMgr_QueryFactory {
    fn base(&self) -> &SQueryFactory {
        &self.base
    }

    fn as_obj_mgr(&self) -> Option<&CObjMgr_QueryFactory> {
        Some(self)
    }

    fn x_make_local_query_data(&self, opts: &Arc<CBlastOptions>) -> Result<Arc<dyn ILocalQueryData>, CException> {
        Ok(Arc::new(CObjMgr_LocalQueryData::new(&self.m_Queries, opts)?))
    }

    fn x_make_remote_query_data(&self) -> Result<Arc<dyn IRemoteQueryData>, CException> {
        Ok(Arc::new(CObjMgr_RemoteQueryData { m_Bioseqs: OnceLock::new(), m_Queries: self.m_Queries.clone() }))
    }
}
