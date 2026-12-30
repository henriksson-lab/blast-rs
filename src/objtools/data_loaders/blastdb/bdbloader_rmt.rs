//! objtools/data_loaders/blastdb/bdbloader_rmt: data loader of BLAST databases at NCBI.
//!
//! Left out: the plugin factory, which no BLAST program uses.
use super::bdbloader::*;
use super::blastdb_adapter::*;
use super::remote_blastdb_adapter::CRemoteBlastDbAdapter;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::data_loader::{CDataLoader, SLoadedTSE};
use crate::objmgr::object_manager::*;
use crate::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use crate::{NCBI_THROW, STR};
use std::sync::Arc;

/// Data loader implementation that uses the blast databases remotely.
pub struct CRemoteBlastDbDataLoader {
    base: CBlastDbDataLoader,
    /// `m_BlastDb` of the base, as what it is
    m_Remote: Arc<CRemoteBlastDbAdapter>,
}

impl CRemoteBlastDbDataLoader {
    /// Prefix used by the data loader name
    pub const kNamePrefix: &'static str = "REMOTE_BLASTDB_";

    /// Register the data loader in the object manager by the name and type of the database. The flag tells if it is a new
    /// one.
    pub fn register_in_object_manager(om: &CObjectManager, dbname: &string, dbtype: EDbType, use_fixed_size_slices: bool, is_default: EIsDefault, priority: TPriority) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        let param = SBlastDbParam::from_name(dbname, dbtype, use_fixed_size_slices);
        let name = Self::get_loader_name_from_args(&param);
        om.register_data_loader(&name, is_default, priority, || Ok(Arc::new(Self::new(name.clone(), &param)?)))
    }

    pub fn get_loader_name_from_args(param: &SBlastDbParam) -> string {
        STR!(Self::kNamePrefix, &param.m_DbName, db_type_to_str(param.m_DbType))
    }

    fn new(loader_name: string, param: &SBlastDbParam) -> Result<Self, CException> {
        if param.m_DbName.is_empty() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Empty BLAST database name");
        }
        let adapter = Arc::new(CRemoteBlastDbAdapter::new(&param.m_DbName, db_type_to_seq_type(param.m_DbType), param.m_UseFixedSizeSlices)?);
        Ok(CRemoteBlastDbDataLoader { base: CBlastDbDataLoader::from_adapter(loader_name, param, adapter.clone()), m_Remote: adapter })
    }
}

impl CDataLoader for CRemoteBlastDbDataLoader {
    fn get_name(&self) -> string {
        self.base.get_name()
    }

    /// With `GetBlobById`, that has another size of slices
    fn get_records(&self, idh: &CSeq_id) -> Result<Vec<SLoadedTSE>, CException> {
        match self.base.x_get_oid(idh)? {
            -1 => Ok(vec![]),
            oid => Ok(vec![self.base.x_load_data(idh, oid, kRmtSequenceSliceSize)?]),
        }
    }

    fn loads_in_batches(&self) -> bool {
        true
    }

    fn get_blobs(&self, ids: &[CSeq_id]) -> Result<Vec<Vec<SLoadedTSE>>, CException> {
        let Some(oids) = self.m_Remote.seqid_to_oid_batch(ids)? else {
            err_post(eDiag_Error, b"Failed to fetch sequences in batch mode");
            return Ok(ids.iter().map(|_| vec![]).collect());
        };
        ids.iter().zip(oids).map(|(idh, oid)| Ok(vec![self.base.x_load_data(idh, oid, kRmtSequenceSliceSize)?])).collect()
    }

    fn get_tax_id(&self, idh: &CSeq_id) -> Result<TTaxId, CException> {
        self.base.get_tax_id(idh)
    }

    fn get_sequence_length(&self, idh: &CSeq_id) -> Result<TSeqPos, CException> {
        self.base.get_sequence_length(idh)
    }

    fn get_sequence_type(&self, idh: &CSeq_id) -> Result<CSeq_inst_EMol, CException> {
        self.base.get_sequence_type(idh)
    }
}
