//! objmgr/data_loader, blob_id: a source of sequences that are loaded when they are asked for.
//!
//! Only the methods that BLAST's own loaders (local and remote BLAST databases) and the one for GenBank implement and BLAST
//! can reach. Left out: labels, hashes, the requests for many ids at once, named annotations, and entries by their number.
use super::annot_selector::SAnnotSelector;
use super::data_source::CDataSource;
use super::objmgr_exception::CLoaderException;
use super::seq_map::{CChunk, kInvalidSeqPos};
use super::tse_chunk_info::CTSE_Chunk_Info;
use super::tse_info::CTSE_Info;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use std::any::Any;
use std::cmp::Ordering;
use std::sync::Arc;

/// The number of an entry in its data source
pub trait CBlobId: Any + Send + Sync {
    fn to_string(&self) -> string;
    /// The other one is of the same data source.
    fn compare(&self, id: &dyn CBlobId) -> Ordering;
    fn as_any(&self) -> &dyn Any;
}

pub type TBlobId = Arc<dyn CBlobId>;

/// `CBlobIdKey`
#[derive(Clone)]
pub struct CBlobIdKey(pub TBlobId);

impl PartialEq for CBlobIdKey {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for CBlobIdKey {}
impl PartialOrd for CBlobIdKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for CBlobIdKey {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.compare(&*other.0)
    }
}

/// A loaded entry
pub enum SLoadedTSE {
    /// What the loaders for BLAST databases put in a `CTSE_Info`. Each scope has one of its own.
    Entry {
        entry: Arc<CSeq_entry>,
        /// The parts of the sequence, in order, if it is loaded later.
        chunks: Vec<Arc<CChunk>>,
    },
    /// An entry of the loader's data source, which all scopes share
    Tse(Arc<CTSE_Info>),
}

/// `CDataLoader::SAccVerFound`: whether the sequence was found, and its accession, if it has one
#[derive(Clone, Default, Debug, PartialEq)]
pub struct SAccVerFound {
    pub sequence_found: bool,
    pub acc_ver: Option<CSeq_id>,
}

#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct SGiFound {
    pub sequence_found: bool,
    /// 0 if there is none
    pub gi: TGi,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct STypeFound {
    pub sequence_found: bool,
    pub type_: CSeq_inst_EMol,
}

impl Default for STypeFound {
    fn default() -> Self {
        STypeFound { sequence_found: false, type_: CSeq_inst::eMol_not_set }
    }
}

pub trait CDataLoader: Send + Sync {
    fn get_name(&self) -> string;

    /// `GetRecords(idh, eBioseqCore)`
    fn get_records(&self, idh: &CSeq_id) -> Result<Vec<SLoadedTSE>, CException>;

    /// The entries that are loaded, for a loader whose entries are shared by the scopes
    fn get_data_source(&self) -> Option<&CDataSource> {
        None
    }

    /// Whether to use `get_blobs` for several sequences, and to load parts of sequences together. For others there is no
    /// difference to loading each when it is needed.
    fn loads_in_batches(&self) -> bool {
        false
    }

    /// `GetBlobs`: the entries for all ids
    fn get_blobs(&self, ids: &[CSeq_id]) -> Result<Vec<Vec<SLoadedTSE>>, CException> {
        ids.iter().map(|idh| self.get_records(idh)).collect()
    }

    /// `GetExternalAnnotRecordsNA`: entries with annotations of a sequence with these ids that is in another entry
    fn get_external_annot_records(&self, ids: &[CSeq_id], sel: Option<&SAnnotSelector>) -> Result<Vec<Arc<CTSE_Info>>, CException> {
        let _ = (ids, sel);
        Ok(vec![])
    }

    /// `GetOrphanAnnotRecordsNA`: entries with annotations of a sequence that they don't have
    fn get_orphan_annot_records(&self, idh: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> Result<Vec<Arc<CTSE_Info>>, CException> {
        let _ = (idh, sel);
        Ok(vec![])
    }

    /// `ResolveConflict`: the best of several entries that have this id
    fn resolve_conflict(&self, id: &CSeq_id_Handle, tse_set: &[Arc<CTSE_Info>]) -> Result<Option<Arc<CTSE_Info>>, CException> {
        let _ = (id, tse_set);
        Ok(None)
    }

    fn get_chunk(&self, _chunk: &Arc<CTSE_Chunk_Info>) -> Result<(), CException> {
        NCBI_THROW!(CLoaderException, eNotImplemented, "CDataLoader::GetChunk() is not implemented in subclass")
    }

    fn get_chunks(&self, chunks: &[Arc<CTSE_Chunk_Info>]) -> Result<(), CException> {
        chunks.iter().try_for_each(|x| self.get_chunk(x))
    }

    /// Whether the ids of a sequence can be asked for without loading it. For others they are those of the loaded sequence.
    fn knows_ids(&self) -> bool {
        false
    }

    /// Only for a loader that `knows_ids`, as the next ones
    fn get_ids(&self, _idh: &CSeq_id) -> Result<Vec<CSeq_id>, CException> {
        Ok(vec![])
    }

    fn get_acc_ver_found(&self, _idh: &CSeq_id) -> Result<SAccVerFound, CException> {
        Ok(SAccVerFound::default())
    }

    fn get_gi_found(&self, _idh: &CSeq_id) -> Result<SGiFound, CException> {
        Ok(SGiFound::default())
    }

    fn get_sequence_length(&self, idh: &CSeq_id) -> Result<TSeqPos, CException> {
        let _ = idh;
        Ok(kInvalidSeqPos)
    }

    fn get_tax_id(&self, idh: &CSeq_id) -> Result<TTaxId, CException>;

    fn get_sequence_type(&self, idh: &CSeq_id) -> Result<CSeq_inst_EMol, CException>;

    /// `GetSequenceTypeFound`
    fn get_sequence_type_found(&self, idh: &CSeq_id) -> Result<STypeFound, CException> {
        match self.get_sequence_type(idh) {
            Ok(type_) => Ok(STypeFound { sequence_found: type_ != CSeq_inst::eMol_not_set, type_ }),
            Err(exc) if exc.is("CLoaderException", CLoaderException::eNotFound as i32) => Ok(STypeFound::default()),
            Err(exc) if exc.is("CLoaderException", CLoaderException::eNoData as i32) => Ok(STypeFound { sequence_found: true, ..Default::default() }),
            Err(exc) => Err(exc),
        }
    }
}
