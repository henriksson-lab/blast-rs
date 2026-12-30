//! objtools/data_loaders/genbank/gbloader: the data loader for GenBank, and its parameters.
//!
//! The only kind of loader here is the one in `gbnative`: NCBI's programs are built without the one for the service PSG.
//! Left out: data that isn't public (`HUP`), and parameters that BLAST never sets (writer, web cookie, enabling WGS, SNP or CDD).
use super::gbnative::CGBDataLoader_Native;
use super::reader::CReader;
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbi_config::{TNode, TParamTree};
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objmgr::data_loader::CDataLoader;
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::objmgr::object_manager::{CObjectManager, EIsDefault, TPriority};
use std::sync::Arc;

pub(super) const GBLOADER_NAME: &str = "GBLOADER";

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum EPreopenConnection {
    ePreopenNever,
    ePreopenAlways,
    #[default]
    ePreopenByConfig,
}
pub use EPreopenConnection::*;

#[derive(Default)]
pub struct CGBLoaderParams {
    pub m_ReaderName: string,
    pub m_LoaderMethod: string,
    pub m_ReaderPtr: Option<Arc<dyn CReader>>,
    pub m_Preopen: EPreopenConnection,
}

/// `s_CheckPSGMethod`
fn s_check_psg_method(loader_method: &[u8]) -> Result<(), CException> {
    if loader_method.split(|c| *c == b';').any(|s| s.eq_ignore_ascii_case(b"psg")) {
        NCBI_THROW!(CLoaderException, eBadConfig, STR!("'PSG' loader method is not available: '", loader_method, "'"));
    }
    Ok(())
}

impl CGBLoaderParams {
    /// `GetUsePSG`: never, but it is an error to ask for it
    fn check_use_psg(&self) -> Result<(), CException> {
        for method in [&self.m_LoaderMethod, &self.m_ReaderName] {
            if !method.is_empty() {
                return s_check_psg_method(method);
            }
        }
        s_check_psg_method(&CGBDataLoader::get_default_loader_method())
    }
}

pub struct CGBDataLoader;

impl CGBDataLoader {
    pub(super) fn get_default_loader_method() -> string {
        g_get_config_string("GENBANK", "LOADER_METHOD", "GENBANK_LOADER_METHOD", "")
    }

    /// `x_GetLoaderMethod`
    pub(super) fn x_get_loader_method(params: Option<(&TParamTree, TNode)>) -> string {
        let method = Self::get_param(params, "loader_method");
        if method.is_empty() { Self::get_default_loader_method() } else { method }
    }

    /// `RegisterInObjectManager(om, reader_ptr)`
    pub fn register_reader(om: &CObjectManager, reader_ptr: Arc<dyn CReader>, is_default: EIsDefault, priority: TPriority) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        Self::register_in_object_manager(om, &CGBLoaderParams { m_ReaderPtr: Some(reader_ptr), ..Default::default() }, is_default, priority)
    }

    pub fn register_in_object_manager(om: &CObjectManager, params: &CGBLoaderParams, is_default: EIsDefault, priority: TPriority) -> Result<(Arc<dyn CDataLoader>, bool), CException> {
        params.check_use_psg()?;
        let name = GBLOADER_NAME.into();
        om.register_data_loader(&name, is_default, priority, || Ok(CGBDataLoader_Native::new(&name, params)?))
    }

    /// `GetLoaderParams`: the section `[genbank]`
    pub(super) fn get_loader_params(params: &TParamTree) -> Option<TNode> {
        params.find_sub_node(0, b"genbank")
    }

    pub(super) fn get_param(params: Option<(&TParamTree, TNode)>, param_name: &str) -> string {
        params.and_then(|(tree, node)| Some(tree.get_value(tree.find_sub_node(node, param_name.as_bytes())?).clone())).unwrap_or_default()
    }
}
