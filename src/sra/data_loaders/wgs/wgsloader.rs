//! sra/data_loaders/wgs/wgsloader: the data loader for the contigs, scaffolds and proteins of WGS projects.
//!
//! Left out: the class factory for loaders that are made by their names, asking for blobs by their ids and for hashes of
//! sequences, which the object manager of BLAST doesn't do, and switching the master descriptors off for a loader.
use super::wgsloader_impl::*;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::data_loader::*;
use crate::objmgr::data_source::CDataSource;
use crate::objmgr::object_manager::{CObjectManager, EIsDefault, TPriority};
use crate::objmgr::tse_chunk_info::CTSE_Chunk_Info;
use std::sync::{Arc, Weak};

type R<T> = Result<T, CException>;

/// `CWGSDataLoader::SLoaderParams`
#[derive(Clone, Default)]
pub struct SLoaderParams {
    pub m_WGSVolPath: string,
    pub m_WGSFiles: Vec<string>,
}

impl SLoaderParams {
    /// `GetLoaderNameFromArgs`
    fn get_loader_name(&self) -> string {
        let mut ret = b"WGSDataLoader".to_vec();
        if !self.m_WGSFiles.is_empty() {
            ret = STR!(ret, ":", self.m_WGSVolPath, "/");
            for it in &self.m_WGSFiles {
                ret.push(b'+');
                ret.extend_from_slice(it);
            }
        } else if !self.m_WGSVolPath.is_empty() {
            ret = STR!(ret, "(", self.m_WGSVolPath, ")");
        }
        ret
    }
}

pub struct CWGSDataLoader {
    m_Name: string,
    m_Impl: CWGSDataLoader_Impl,
    m_DataSource: CDataSource,
}

impl CWGSDataLoader {
    /// `RegisterInObjectManager(om, params)`
    pub fn register(om: &CObjectManager, params: &SLoaderParams, is_default: EIsDefault, priority: TPriority) -> R<(Arc<dyn CDataLoader>, bool)> {
        // GetDefaultPriority
        let priority = if priority == CObjectManager::kPriority_Default { CObjectManager::kPriority_Replace } else { priority };
        let m_Name = params.get_loader_name();
        om.register_data_loader(&m_Name.clone(), is_default, priority, || {
            let m_Impl = CWGSDataLoader_Impl::new(params)?;
            Ok(Arc::new_cyclic(|this: &Weak<Self>| {
                let m_DataSource = CDataSource::new();
                m_DataSource.set_loader(this.clone());
                CWGSDataLoader { m_Name, m_Impl, m_DataSource }
            }))
        })
    }

    /// `RegisterInObjectManager(om)`: for all projects in NCBI's archive, by their accessions
    pub fn register_in_object_manager(om: &CObjectManager, is_default: EIsDefault, priority: TPriority) -> R<(Arc<dyn CDataLoader>, bool)> {
        Self::register(om, &SLoaderParams::default(), is_default, priority)
    }

    /// `RegisterInObjectManager(om, dir_path, wgs_files)`
    pub fn register_files(om: &CObjectManager, dir_path: &string, wgs_files: &[string], is_default: EIsDefault, priority: TPriority) -> R<(Arc<dyn CDataLoader>, bool)> {
        Self::register(om, &SLoaderParams { m_WGSVolPath: dir_path.clone(), m_WGSFiles: wgs_files.to_vec() }, is_default, priority)
    }
}

impl CDataLoader for CWGSDataLoader {
    fn get_name(&self) -> string {
        self.m_Name.clone()
    }

    fn get_data_source(&self) -> Option<&CDataSource> {
        Some(&self.m_DataSource)
    }

    fn get_records(&self, idh: &CSeq_id) -> R<Vec<SLoadedTSE>> {
        Ok(self.m_Impl.get_records(&self.m_DataSource, &CSeq_id_Handle::get_handle(idh))?.into_iter().map(SLoadedTSE::Tse).collect())
    }

    fn get_chunk(&self, chunk: &Arc<CTSE_Chunk_Info>) -> R<()> {
        self.m_Impl.get_chunk(chunk)
    }

    fn knows_ids(&self) -> bool {
        true
    }

    fn get_ids(&self, idh: &CSeq_id) -> R<Vec<CSeq_id>> {
        self.m_Impl.get_ids(&CSeq_id_Handle::get_handle(idh))
    }

    fn get_acc_ver_found(&self, idh: &CSeq_id) -> R<SAccVerFound> {
        self.m_Impl.get_acc_ver(&CSeq_id_Handle::get_handle(idh))
    }

    fn get_gi_found(&self, idh: &CSeq_id) -> R<SGiFound> {
        self.m_Impl.get_gi(&CSeq_id_Handle::get_handle(idh))
    }

    fn get_tax_id(&self, idh: &CSeq_id) -> R<TTaxId> {
        self.m_Impl.get_tax_id(&CSeq_id_Handle::get_handle(idh))
    }

    fn get_sequence_length(&self, idh: &CSeq_id) -> R<TSeqPos> {
        self.m_Impl.get_sequence_length(&CSeq_id_Handle::get_handle(idh))
    }

    fn get_sequence_type(&self, idh: &CSeq_id) -> R<CSeq_inst_EMol> {
        Ok(self.get_sequence_type_found(idh)?.type_)
    }

    fn get_sequence_type_found(&self, idh: &CSeq_id) -> R<STypeFound> {
        self.m_Impl.get_sequence_type(&CSeq_id_Handle::get_handle(idh))
    }
}
