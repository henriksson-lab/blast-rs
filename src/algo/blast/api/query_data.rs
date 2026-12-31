//! algo/blast/api/query_data: the queries of a search, in the forms that a local and a remote search use.
use super::blast_aux::{CBLAST_SequenceBlk, CBlastQueryInfo};
use super::blast_options::CBlastOptions;
use super::core_ref::CCoreRef;
use super::blast_types::{TQueryMessages, TSearchMessages};
use super::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seqloc::CSeq_loc;
use ncbi_toolkit::objects::seqset::CBioseq_set;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, OnceLock, RwLock};

/// The data members of `ILocalQueryData`
#[derive(Default)]
pub struct SLocalQueryData {
    /// Sequence data for all queries
    pub m_SeqBlk: CBLAST_SequenceBlk,
    /// Context/offset data for all queries
    pub m_QueryInfo: CBlastQueryInfo,
    /// Error/warning messages are stored here
    pub m_Messages: RwLock<TSearchMessages>,
    m_SumOfSequenceLengths: AtomicUsize,
}

/// Provides access (not ownership) to the C structures used to configure local BLAST search class implementations
pub trait ILocalQueryData: Send + Sync {
    fn base(&self) -> &SLocalQueryData;

    /// Accessor for the BLAST_SequenceBlk structure
    fn get_sequence_blk(&self) -> Result<*mut BLAST_SequenceBlk, CException>;
    /// The same for reading
    fn sequence_blk(&self) -> Result<Option<CCoreRef<'_, BLAST_SequenceBlk>>, CException> {
        // Safety: this object owns it, and it doesn't change after it was made
        Ok(unsafe { CCoreRef::new(self.get_sequence_blk()?) })
    }
    /// Accessor for the BlastQueryInfo structure
    fn get_query_info(&self) -> Result<*mut BlastQueryInfo, CException>;
    /// The same for reading
    fn query_info(&self) -> Result<Option<CCoreRef<'_, BlastQueryInfo>>, CException> {
        // Safety: this object owns it, and it doesn't change after it was made
        Ok(unsafe { CCoreRef::new(self.get_query_info()?) })
    }
    /// Get the number of queries.
    fn get_num_queries(&self) -> usize;
    /// Get the Seq_loc for the sequence indicated by index.
    fn get_seq_loc(&self, index: usize) -> Result<Arc<CSeq_loc>, CException>;
    /// Get the length of the sequence indicated by index.
    fn get_seq_length(&self, index: usize) -> Result<usize, CException>;

    /// Compute the sum of all the sequence's lengths
    fn get_sum_of_sequence_lengths(&self) -> Result<usize, CException> {
        let m_sum = &self.base().m_SumOfSequenceLengths;
        if m_sum.load(Relaxed) == 0 {
            let mut sum = 0;
            for i in 0..self.get_num_queries() {
                match self.get_seq_length(i) {
                    Ok(len) => sum += len,
                    Err(e) if e.is_a("CBlastException") => {} // ignore errors if the length could not be retrieved
                    Err(e) => return Err(e),
                }
            }
            m_sum.store(sum, Relaxed);
        }
        Ok(m_sum.load(Relaxed))
    }

    /// Retrieve all error/warning messages
    fn get_messages(&self) -> TSearchMessages {
        self.base().m_Messages.read().unwrap_or_else(|e| e.into_inner()).clone()
    }

    /// Get error/warning messages for a specific query
    fn get_query_messages(&self, index: usize) -> Result<TQueryMessages, CException> {
        self.x_validate_index(index)?;
        Ok(self.base().m_Messages.read().unwrap_or_else(|e| e.into_inner())[index].clone())
    }

    /// Determine if a given query sequence is valid or not
    fn is_valid_query(&self, index: usize) -> Result<bool, CException> {
        self.x_validate_index(index)?;

        let query_info = deref(self.query_info()?)?;
        Ok(!query_info.contexts()[query_info.first_context as usize..].iter().any(|context| context.query_index == index as i32 && context.is_valid == 0))
    }

    /// Determine if at least one query sequence is valid or not
    fn is_at_least_one_query_valid(&self) -> Result<bool, CException> {
        for i in 0..self.get_num_queries() {
            if self.is_valid_query(i)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Frees the cached sequence data structure (as this is usually the larger data structure). This is
    /// to be used in the context of query splitting ONLY, as the sequence data for the full query is
    /// only needed to set up the BlastScoreBlk and Blast_KarlinBlks, and can be deleted afterwards.
    fn flush_sequence_data(&self) {
        // Safety: nobody uses the pointer from `get_sequence_blk()` any more
        unsafe { self.base().m_SeqBlk.reset(core::ptr::null_mut()) };
    }

    /// Validate offset in query vector; as in the original the number of queries itself passes.
    fn x_validate_index(&self, index: usize) -> Result<(), CException> {
        if index > self.get_num_queries() {
            let msg = format!("Index {index} out of range ({} max)", self.get_num_queries());
            return Err(CException::new(file!(), line!(), "out_of_range", 0, msg.into_bytes()));
        }
        Ok(())
    }
}

/// `IRemoteQueryData::TSeqLocs`
pub type TSeqLocs = Vec<Arc<CSeq_loc>>;

/// Provides access to the objects used to configure remote BLAST search class implementations
pub trait IRemoteQueryData: Send + Sync {
    /// Accessor for the CBioseq_set.
    fn get_bioseq_set(&self) -> Result<Arc<CBioseq_set>, CException>;
    /// Accessor for the TSeqLocs.
    fn get_seq_locs(&self) -> Result<TSeqLocs, CException>;
}

/// The data members of `IQueryFactory`
#[derive(Default)]
pub struct SQueryFactory {
    m_LocalQueryData: OnceLock<Arc<dyn ILocalQueryData>>,
    m_RemoteQueryData: OnceLock<Arc<dyn IRemoteQueryData>>,
}

/// Source of query sequence data for BLAST. Provides an interface for search classes to retrieve
/// sequence data to be used in local/remote searches without coupling them to the actual source of the
/// data. Concrete factories cache the data they made.
pub trait IQueryFactory: Send + Sync {
    fn base(&self) -> &SQueryFactory;

    /// `dynamic_cast<CObjMgr_QueryFactory*>`
    fn as_obj_mgr(&self) -> Option<&CObjMgr_QueryFactory> {
        None
    }

    fn x_make_local_query_data(&self, opts: &Arc<CBlastOptions>) -> Result<Arc<dyn ILocalQueryData>, CException>;
    fn x_make_remote_query_data(&self) -> Result<Arc<dyn IRemoteQueryData>, CException>;

    /// Creates and caches an ILocalQueryData
    fn make_local_query_data(&self, opts: &Arc<CBlastOptions>) -> Result<Arc<dyn ILocalQueryData>, CException> {
        if self.base().m_LocalQueryData.get().is_none() {
            let _ = self.base().m_LocalQueryData.set(self.x_make_local_query_data(opts)?);
        }
        Ok(self.base().m_LocalQueryData.get().unwrap().clone())
    }

    /// Creates and caches an IRemoteQueryData
    fn make_remote_query_data(&self) -> Result<Arc<dyn IRemoteQueryData>, CException> {
        if self.base().m_RemoteQueryData.get().is_none() {
            let _ = self.base().m_RemoteQueryData.set(self.x_make_remote_query_data()?);
        }
        Ok(self.base().m_RemoteQueryData.get().unwrap().clone())
    }
}
