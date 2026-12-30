//! objmgr/object_manager: the registry of data loaders.
use super::data_loader::CDataLoader;
use super::objmgr_exception::CObjMgrException;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

pub type TPriority = i32;

const NCBI_ERRCODE_ObjMgr_Main: i32 = 1201;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EIsDefault {
    eDefault,
    eNonDefault,
}
pub use EIsDefault::*;

#[derive(Clone)]
pub(super) struct SDataSource {
    pub(super) loader: Arc<dyn CDataLoader>,
    pub(super) priority: TPriority,
    is_default: bool,
}

pub struct CObjectManager {
    m_mapNameToLoader: Mutex<BTreeMap<string, SDataSource>>,
}

impl CObjectManager {
    /// Default priority for explicit entries
    pub const kPriority_Entry: TPriority = 9;
    /// Default priority for local data storage
    pub const kPriority_Local: TPriority = 44;
    /// Default priority for replacement loaders
    pub const kPriority_Replace: TPriority = 88;
    /// Default priority for main loaders
    pub const kPriority_Loader: TPriority = 99;
    /// Use default priority for added data
    pub const kPriority_Default: TPriority = -1;
    pub const kPriority_NotSet: TPriority = -1;

    /// Return the existing object manager or create one.
    pub fn get_instance() -> &'static CObjectManager {
        static INSTANCE: OnceLock<CObjectManager> = OnceLock::new();
        INSTANCE.get_or_init(|| CObjectManager { m_mapNameToLoader: Mutex::new(BTreeMap::new()) })
    }

    fn x_loaders(&self) -> MutexGuard<'_, BTreeMap<string, SDataSource>> {
        self.m_mapNameToLoader.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// `CDataLoader::RegisterInObjectManager`: the loader made by `create`, or the one already
    /// registered with this name. The flag tells if it is a new one.
    pub fn register_data_loader(
        &self,
        name: &string,
        is_default: EIsDefault,
        priority: TPriority,
        create: impl FnOnce() -> Result<Arc<dyn CDataLoader>, CException>,
    ) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        if let Some(ds) = self.x_loaders().get(name) {
            return Ok((ds.loader.clone(), false));
        }
        // The new loader may look for others, so the lock isn't kept; the mutex of the original is recursive.
        let loader = create().inspect_err(|e| {
            if e.is_a("CObjMgrException") {
                err_post_x(NCBI_ERRCODE_ObjMgr_Main, 4, eDiag_Warning, &STR!("CObjectManager::RegisterDataLoader: ", e.get_msg()));
            }
        })?;
        let priority = if priority == Self::kPriority_Default { Self::kPriority_Loader } else { priority };
        let mut loaders = self.x_loaders();
        if let Some(ds) = loaders.get(name) {
            return Ok((ds.loader.clone(), false));
        }
        loaders.insert(name.clone(), SDataSource { loader: loader.clone(), priority, is_default: is_default == eDefault });
        Ok((loader, true))
    }

    /// Try to find a registered data loader by name.
    pub fn find_data_loader(&self, loader_name: &[u8]) -> Option<Arc<dyn CDataLoader>> {
        self.x_loaders().get(loader_name).map(|ds| ds.loader.clone())
    }

    /// Get names of all registered data loaders.
    pub fn get_registered_names(&self, names: &mut Vec<string>) {
        names.extend(self.x_loaders().keys().cloned());
    }

    /// Revoke previously registered data loader.
    pub fn revoke_data_loader(&self, loader_name: &[u8]) -> Result<bool, CException> {
        if self.x_loaders().remove(loader_name).is_none() {
            NCBI_THROW!(CObjMgrException, eRegisterError, STR!("Data loader ", loader_name, " not registered"));
        }
        Ok(true)
    }

    pub(super) fn acquire_data_loader(&self, loader_name: &[u8]) -> Result<SDataSource, CException> {
        match self.x_loaders().get(loader_name) {
            Some(ds) => Ok(ds.clone()),
            None => NCBI_THROW!(CObjMgrException, eRegisterError, STR!("Data loader ", loader_name, " not found")),
        }
    }

    pub(super) fn acquire_default_data_sources(&self) -> Vec<SDataSource> {
        self.x_loaders().values().filter(|ds| ds.is_default).cloned().collect()
    }
}
