//! objtools/data_loaders/blastdb/bdbloader: data loader of BLAST databases.
//!
//! Left out: the plugin factory, which no BLAST program uses.
use super::blastdb_adapter::*;
use super::cached_sequence::CCachedSequence;
use super::local_blastdb_adapter::CLocalBlastDbAdapter;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbithr::CThread;
use crate::corelib::string;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::*;
use crate::objmgr::data_loader::{CDataLoader, SLoadedTSE};
use crate::objmgr::object_manager::*;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use crate::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use crate::{NCBI_THROW, STR};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// Describes the type of blast database to use
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EDbType {
    /// nucleotide database
    eNucleotide = 0,
    /// protein database
    eProtein = 1,
    /// protein is attempted first, then nucleotide
    eUnknown = 2,
}

pub struct SBlastDbParam {
    pub m_DbName: string,
    pub m_DbType: EDbType,
    pub m_UseFixedSizeSlices: bool,
    pub m_BlastDbHandle: Option<Arc<CSeqDB>>,
}

impl SBlastDbParam {
    pub fn from_name(db_name: &string, dbtype: EDbType, use_fixed_size_slices: bool) -> Self {
        SBlastDbParam { m_DbName: db_name.clone(), m_DbType: dbtype, m_UseFixedSizeSlices: use_fixed_size_slices, m_BlastDbHandle: None }
    }

    pub fn from_db(db_handle: Arc<CSeqDB>, use_fixed_size_slices: bool) -> Result<Self, CException> {
        Ok(SBlastDbParam {
            m_DbName: db_handle.get_db_name_list().clone(),
            m_DbType: seq_type_to_db_type(db_handle.get_sequence_type()?),
            m_UseFixedSizeSlices: use_fixed_size_slices,
            m_BlastDbHandle: Some(db_handle),
        })
    }
}

pub(super) fn db_type_to_str(dbtype: EDbType) -> &'static str {
    match dbtype {
        EDbType::eNucleotide => "Nucleotide",
        EDbType::eProtein => "Protein",
        EDbType::eUnknown => "Unknown",
    }
}

pub(super) fn db_type_to_seq_type(dbtype: EDbType) -> ESeqType {
    match dbtype {
        EDbType::eNucleotide => ESeqType::eNucleotide,
        EDbType::eProtein => ESeqType::eProtein,
        EDbType::eUnknown => ESeqType::eUnknown,
    }
}

fn seq_type_to_db_type(seq_type: ESeqType) -> EDbType {
    match seq_type {
        ESeqType::eNucleotide => EDbType::eNucleotide,
        ESeqType::eProtein => EDbType::eProtein,
        _ => EDbType::eUnknown,
    }
}

/// Data loader implementation that uses the blast databases.
pub struct CBlastDbDataLoader {
    m_LoaderName: string,
    /// Is this database protein or nucleotide?
    m_DBType: EDbType,
    /// The sequence database
    m_BlastDb: Arc<dyn IBlastDbAdapter>,
    /// ID to OID translation
    m_Ids: Mutex<HashMap<string, i32>>,
    /// Configuration value specified to the CCachedSequences
    m_UseFixedSizeSlices: bool,
}

impl CBlastDbDataLoader {
    /// Register the data loader in the object manager by the name and type of the database. The flag
    /// tells if it is a new one.
    pub fn register_in_object_manager(
        om: &CObjectManager,
        dbname: &string,
        dbtype: EDbType,
        use_fixed_size_slices: bool,
        is_default: EIsDefault,
        priority: TPriority,
    ) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        Self::x_register(om, SBlastDbParam::from_name(dbname, dbtype, use_fixed_size_slices), is_default, priority)
    }

    /// The same for an open database
    pub fn register_in_object_manager_db(
        om: &CObjectManager,
        db_handle: Arc<CSeqDB>,
        use_fixed_size_slices: bool,
        is_default: EIsDefault,
        priority: TPriority,
    ) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        Self::x_register(om, SBlastDbParam::from_db(db_handle, use_fixed_size_slices)?, is_default, priority)
    }

    fn x_register(om: &CObjectManager, param: SBlastDbParam, is_default: EIsDefault, priority: TPriority) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        let name = Self::get_loader_name_from_args(&param);
        om.register_data_loader(&name, is_default, priority, || Ok(Arc::new(Self::new(name.clone(), &param)?)))
    }

    pub fn get_loader_name_from_args(param: &SBlastDbParam) -> string {
        let t_id = CThread::get_self();
        let thread = if t_id != 0 { format!("THREAD{t_id}_") } else { String::new() };
        STR!("BLASTDB_", thread, &param.m_DbName, db_type_to_str(param.m_DbType))
    }

    /// `GetLoaderNameFromArgs(db_handle)`
    pub fn get_loader_name_from_db(db_handle: &Arc<CSeqDB>) -> Result<string, CException> {
        Ok(Self::get_loader_name_from_args(&SBlastDbParam::from_db(db_handle.clone(), true)?))
    }

    /// A loader for `CScope::add_data_loader_object`, which the object manager doesn't know
    pub(crate) fn for_scope(db_handle: Arc<CSeqDB>) -> Result<Arc<dyn CDataLoader>, CException> {
        let param = SBlastDbParam::from_db(db_handle, true)?;
        Ok(Arc::new(Self::new(Self::get_loader_name_from_args(&param), &param)?))
    }

    fn new(loader_name: string, param: &SBlastDbParam) -> Result<Self, CException> {
        let adapter = match &param.m_BlastDbHandle {
            Some(db) => CLocalBlastDbAdapter::new(db.clone()),
            None if !param.m_DbName.is_empty() => CLocalBlastDbAdapter::from_name(&param.m_DbName, db_type_to_seq_type(param.m_DbType))?,
            None => NCBI_THROW!(CSeqDBException, eArgErr, "Empty BLAST database handle"),
        };
        Ok(Self::from_adapter(loader_name, param, Arc::new(adapter)))
    }

    pub(super) fn from_adapter(loader_name: string, param: &SBlastDbParam, adapter: Arc<dyn IBlastDbAdapter>) -> Self {
        CBlastDbDataLoader {
            m_LoaderName: loader_name,
            m_DBType: param.m_DbType,
            m_BlastDb: adapter,
            m_Ids: Mutex::default(),
            m_UseFixedSizeSlices: param.m_UseFixedSizeSlices,
        }
    }

    /// Load sequence data from the BLAST database, for a sequence that is known to be there.
    pub(super) fn x_load_data(&self, idh: &CSeq_id, oid: i32, slice_size: TSeqPos) -> Result<SLoadedTSE, CException> {
        debug_assert!(oid != -1);
        let cached = CCachedSequence::new(self.m_BlastDb.clone(), idh, oid, self.m_UseFixedSizeSlices, slice_size)?;
        {
            let mut ids = self.m_Ids.lock().unwrap_or_else(|e| e.into_inner());
            cached.register_ids(|id, oid| {
                ids.insert(id.as_fasta_string(), oid);
            })?;
        }
        let (entry, chunks) = cached.split_seq_data()?;
        Ok(SLoadedTSE::Entry { entry: Arc::new(entry), chunks })
    }

    /// Gets the OID from m_Ids cache or the BLAST databases; -1 if it is not there
    pub(super) fn x_get_oid(&self, seqid: &CSeq_id) -> Result<i32, CException> {
        let key = seqid.as_fasta_string();
        if let Some(oid) = self.m_Ids.lock().unwrap_or_else(|e| e.into_inner()).get(&key) {
            return Ok(*oid);
        }

        let mut oid = -1;
        if !self.m_BlastDb.seqid_to_oid(seqid, &mut oid)? {
            return Ok(-1);
        }

        // Test for deflines. If the filtering eliminates the Seq-id we are interested in, we just
        // pretend we don't know anything about this Seq-id. If there are other data loaders
        // installed, they will have an opportunity to resolve the Seq-id.
        if !self.m_BlastDb.get_seq_ids(oid)?.iter().any(|id| seqid.compare(id) == e_YES) {
            return Ok(-1);
        }

        self.m_Ids.lock().unwrap_or_else(|e| e.into_inner()).insert(key, oid);
        Ok(oid)
    }
}

impl CDataLoader for CBlastDbDataLoader {
    fn get_name(&self) -> string {
        self.m_LoaderName.clone()
    }

    /// Load TSE. A blob is the oid together with the id that was asked for, as the Bioseq has the
    /// deflines of this id.
    fn get_records(&self, idh: &CSeq_id) -> Result<Vec<SLoadedTSE>, CException> {
        match self.x_get_oid(idh)? {
            -1 => Ok(vec![]),
            oid => Ok(vec![self.x_load_data(idh, oid, kSequenceSliceSize)?]),
        }
    }

    fn get_tax_id(&self, idh: &CSeq_id) -> Result<TTaxId, CException> {
        self.m_BlastDb.get_tax_id(idh)
    }

    /// Returns the sequence length or kInvalidSeqPos if the sequence is not found
    fn get_sequence_length(&self, idh: &CSeq_id) -> Result<TSeqPos, CException> {
        let mut oid = 0;
        if self.m_BlastDb.seqid_to_oid(idh, &mut oid)? {
            return Ok(self.m_BlastDb.get_seq_length(oid)? as TSeqPos);
        }
        Ok(kInvalidSeqPos)
    }

    fn get_sequence_type(&self, _idh: &CSeq_id) -> Result<CSeq_inst_EMol, CException> {
        Ok(match self.m_DBType {
            EDbType::eNucleotide => CSeq_inst::eMol_na,
            EDbType::eProtein => CSeq_inst::eMol_aa,
            EDbType::eUnknown => CSeq_inst::eMol_not_set,
        })
    }
}
