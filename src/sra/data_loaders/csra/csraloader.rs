//! sra/data_loaders/csra/csraloader: the data loader for the reads and the reference sequences of SRA runs.
//!
//! Left out: annotations, that is the alignments of the reads and graphs made from them, with their parameters, and the names for them.
//! The object manager asks for the annotations of a sequence when it looks for features, but there are none among them.
use super::csraloader_impl::*;
use crate::STR;
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::data_loader::*;
use crate::objmgr::data_source::CDataSource;
use crate::objmgr::object_manager::{CObjectManager, EIsDefault, TPriority};
use crate::objmgr::tse_chunk_info::CTSE_Chunk_Info;
use std::sync::{Arc, Weak};

type R<T> = Result<T, CException>;

/// `CCSRADataLoader::SLoaderParams`
#[derive(Clone, Default)]
pub struct SLoaderParams {
    pub m_DirPath: string,
    pub m_CSRAFiles: Vec<string>,
}

impl SLoaderParams {
    /// `GetLoaderName`
    pub fn get_loader_name(&self) -> string {
        let mut str = STR!("CCSRADataLoader:", &self.m_DirPath);
        if !self.m_CSRAFiles.is_empty() {
            str.extend_from_slice(b"/files=");
            for it in &self.m_CSRAFiles {
                str.push(b'+');
                str.extend_from_slice(it);
            }
        }
        str
    }
}

pub struct CCSRADataLoader {
    m_Name: string,
    m_Impl: CCSRADataLoader_Impl,
    m_DataSource: CDataSource,
}

impl CCSRADataLoader {
    /// `RegisterInObjectManager(om, params)`
    pub fn register(om: &CObjectManager, params: &SLoaderParams, is_default: EIsDefault, priority: TPriority) -> R<(Arc<dyn CDataLoader>, bool)> {
        // GetDefaultPriority
        let priority = if priority == CObjectManager::kPriority_Default { CObjectManager::kPriority_Replace } else { priority };
        let m_Name = params.get_loader_name();
        om.register_data_loader(&m_Name.clone(), is_default, priority, || {
            let m_Impl = CCSRADataLoader_Impl::new(params)?;
            Ok(Arc::new_cyclic(|this: &Weak<Self>| {
                let m_DataSource = CDataSource::new();
                m_DataSource.set_loader(this.clone());
                CCSRADataLoader { m_Name, m_Impl, m_DataSource }
            }))
        })
    }

    /// `RegisterInObjectManager(om)`: for all runs in NCBI's archive, by their accessions
    pub fn register_in_object_manager(om: &CObjectManager, is_default: EIsDefault, priority: TPriority) -> R<(Arc<dyn CDataLoader>, bool)> {
        let mut params = SLoaderParams::default();
        NStr::split(&g_get_config_string("CSRA", "ACCESSIONS", "", ""), b",", &mut params.m_CSRAFiles, 0)?;
        Self::register(om, &params, is_default, priority)
    }

    /// `RegisterInObjectManager(om, dir_path, csra_files)`
    pub fn register_files(om: &CObjectManager, dir_path: &string, csra_files: &[string], is_default: EIsDefault, priority: TPriority) -> R<(Arc<dyn CDataLoader>, bool)> {
        Self::register(om, &SLoaderParams { m_DirPath: dir_path.clone(), m_CSRAFiles: csra_files.to_vec() }, is_default, priority)
    }
}

impl CDataLoader for CCSRADataLoader {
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
