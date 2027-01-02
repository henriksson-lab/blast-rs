//! algo/blast/api/query_data: the queries of a search, in the forms that a local and a remote search use.
use super::blast_options::CBlastOptions;
use super::blast_types::{TQueryMessages, TSearchMessages};
use super::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::seqloc::CSeq_loc;
use ncbi_toolkit::objects::seqset::CBioseq_set;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use core::ops::{Deref, DerefMut};
use std::sync::{Arc, OnceLock, RwLock, RwLockReadGuard, RwLockWriteGuard};

/// The data members of `ILocalQueryData`
#[derive(Default)]
pub struct SLocalQueryData {
    /// Sequence data for all queries
    m_SeqBlk: RwLock<Option<Box<BLAST_SequenceBlk>>>,
    /// Context/offset data for all queries
    m_QueryInfo: RwLock<Option<Box<BlastQueryInfo>>>,
    /// Error/warning messages are stored here
    pub m_Messages: RwLock<TSearchMessages>,
    m_SumOfSequenceLengths: AtomicUsize,
}

/// A structure of the query data, for reading. Nobody can change it while this exists.
pub struct CQueryPart<'a, T>(RwLockReadGuard<'a, Option<Box<T>>>);

impl<T> Deref for CQueryPart<'_, T> {
    type Target = T;
    fn deref(&self) -> &T {
        self.0.as_deref().expect("made before")
    }
}

/// The same for changes. Nobody else can use it while this exists.
pub struct CQueryPartMut<'a, T>(RwLockWriteGuard<'a, Option<Box<T>>>);

impl<T> Deref for CQueryPartMut<'_, T> {
    type Target = T;
    fn deref(&self) -> &T {
        self.0.as_deref().expect("made before")
    }
}

impl<T> DerefMut for CQueryPartMut<'_, T> {
    fn deref_mut(&mut self) -> &mut T {
        self.0.as_deref_mut().expect("made before")
    }
}

fn s_read<T>(part: &RwLock<Option<Box<T>>>) -> RwLockReadGuard<'_, Option<Box<T>>> {
    part.read().unwrap_or_else(|e| e.into_inner())
}

fn s_write<T>(part: &RwLock<Option<Box<T>>>) -> RwLockWriteGuard<'_, Option<Box<T>>> {
    part.write().unwrap_or_else(|e| e.into_inner())
}

/// Provides access (not ownership) to the C structures used to configure local BLAST search class implementations
pub trait ILocalQueryData: Send + Sync {
    fn base(&self) -> &SLocalQueryData;

    /// Makes the BLAST_SequenceBlk structure, and marks the contexts that are invalid
    fn x_make_sequence_blk(&self, query_info: &mut BlastQueryInfo) -> Result<Box<BLAST_SequenceBlk>, CException>;
    /// Makes the BlastQueryInfo structure
    fn x_make_query_info(&self) -> Result<Box<BlastQueryInfo>, CException>;

    // Who needs both structures gets the sequences first, as they do here: then nobody waits for somebody who waits.

    /// Accessor for the BLAST_SequenceBlk structure, which is made when it's needed
    fn get_sequence_blk(&self) -> Result<CQueryPart<'_, BLAST_SequenceBlk>, CException> {
        loop {
            let part = s_read(&self.base().m_SeqBlk);
            if part.is_some() {
                return Ok(CQueryPart(part));
            }
            drop(part);
            self.set_sequence_blk()?;
        }
    }
    /// The same for changes
    fn set_sequence_blk(&self) -> Result<CQueryPartMut<'_, BLAST_SequenceBlk>, CException> {
        let mut part = s_write(&self.base().m_SeqBlk);
        if part.is_none() {
            *part = Some(self.x_make_sequence_blk(&mut *self.set_query_info()?)?);
        }
        Ok(CQueryPartMut(part))
    }
    /// Accessor for the BlastQueryInfo structure, which is made when it's needed
    fn get_query_info(&self) -> Result<CQueryPart<'_, BlastQueryInfo>, CException> {
        loop {
            let part = s_read(&self.base().m_QueryInfo);
            if part.is_some() {
                return Ok(CQueryPart(part));
            }
            drop(part);
            self.set_query_info()?;
        }
    }
    /// The same for changes
    fn set_query_info(&self) -> Result<CQueryPartMut<'_, BlastQueryInfo>, CException> {
        let mut part = s_write(&self.base().m_QueryInfo);
        if part.is_none() {
            *part = Some(self.x_make_query_info()?);
        }
        Ok(CQueryPartMut(part))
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

        let query_info = self.get_query_info()?;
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
        *s_write(&self.base().m_SeqBlk) = None;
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
