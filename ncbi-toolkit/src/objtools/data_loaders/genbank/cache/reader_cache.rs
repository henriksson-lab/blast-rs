//! objtools/data_loaders/genbank/cache/reader_cache: the reader that looks for data in a cache on disk.
//!
//! The cache is a plugin (`ICache`), and no program of BLAST has one: the original says that its driver "is not available",
//! and goes on with a reader that never finds anything. So does this one. Left out: what is done with a cache, and to look
//! for a dynamic library with such a plugin.
use super::super::blob_id::*;
use super::super::reader::*;
use super::super::request_result::*;
use crate::STR;
use crate::corelib::ncbi_config::{TNode, TParamTree};
use crate::corelib::ncbidiag::{eDiag_Error, err_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objmgr::annot_selector::SAnnotSelector;

type R<T> = Result<T, CException>;
type TParams<'a> = Option<(&'a TParamTree, TNode)>;

pub struct CCacheReader {
    m_Base: CReaderBase,
}

/// The parameters of the cache for ids, or that for entries
struct SCacheParams {
    /// a list, separated by ':'
    m_Driver: Vec<u8>,
    m_Share: Option<Vec<u8>>,
}

/// `GetCacheParams`: none if there is an empty driver, which means no cache. The other parameters are for the driver.
fn s_get_cache_params(src_params: TParams, section_name: &str) -> Option<SCacheParams> {
    let find = |(tree, node): (&TParamTree, TNode), name: &str| tree.find_sub_node(node, name.as_bytes()).map(|x| tree.get_value(x).clone());
    let section = src_params.and_then(|(tree, node)| Some((tree, tree.find_sub_node(node, section_name.as_bytes())?)));
    let driver = section.and_then(|x| find(x, "driver"));
    if driver.as_ref().is_some_and(|x| x.is_empty()) {
        return None;
    }
    Some(SCacheParams { m_Driver: driver.unwrap_or_else(|| b"bdb".to_vec()), m_Share: section.and_then(|x| find(x, "share_cache")) })
}

/// `InitializeCache` of the reader and of the writer; the parameters are those of the driver "cache"
pub(super) fn s_initialize_cache(params: TParams) -> R<()> {
    let caches = ["id_cache", "blob_cache"].map(|name| s_get_cache_params(params, name));
    for share in caches.iter().flatten().filter_map(|x| x.m_Share.as_ref()) {
        // nothing is there to be shared
        NStr::string_to_bool(share)?;
    }
    for cache in caches.iter().flatten() {
        // `CreateInstanceFromList`
        for drv_name in cache.m_Driver.split(|c| *c == b':').filter(|x| !x.is_empty()) {
            let exc = super::super::gbnative::s_unknown_driver(drv_name);
            err_post_x(super::super::gbnative::NCBI_ERRCODE_Corelib_PluginMgr, 1, eDiag_Error, &STR!(drv_name, " is not available ::", exc.what()));
        }
    }
    Ok(())
}

impl CCacheReader {
    pub fn new() -> Self {
        let reader = CCacheReader { m_Base: CReaderBase::new() };
        reader.set_maximum_connections(1);
        reader
    }

    pub fn initialize_cache(&self, params: TParams) -> R<()> {
        s_initialize_cache(params)
    }
}

impl Default for CCacheReader {
    fn default() -> Self {
        Self::new()
    }
}

impl CReader for CCacheReader {
    fn base(&self) -> &CReaderBase {
        &self.m_Base
    }

    fn x_add_connection_slot(&self, _conn: TConn) {}
    fn x_remove_connection_slot(&self, _conn: TConn) {}
    fn x_disconnect_at_slot(&self, _conn: TConn, _failed: bool) {}
    fn x_connect_at_slot(&self, _conn: TConn) -> R<()> {
        Ok(())
    }

    fn get_retry_count(&self) -> i32 {
        2
    }

    fn may_be_skipped_on_errors(&self) -> bool {
        true
    }

    // there is no cache

    fn load_seq_id_seq_ids(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle) -> R<bool> {
        Ok(false)
    }
    fn load_seq_id_gi(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle) -> R<bool> {
        Ok(false)
    }
    fn load_seq_id_acc_ver(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle) -> R<bool> {
        Ok(false)
    }
    fn load_seq_id_tax_id(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle) -> R<bool> {
        Ok(false)
    }
    fn load_sequence_length(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle) -> R<bool> {
        Ok(false)
    }
    fn load_sequence_type(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle) -> R<bool> {
        Ok(false)
    }
    fn load_seq_id_blob_ids(&self, _result: &CReaderRequestResult, _seq_id: &CSeq_id_Handle, _sel: Option<&SAnnotSelector>) -> R<bool> {
        Ok(false)
    }
    fn load_blob_state(&self, _result: &CReaderRequestResult, _blob_id: &CBlob_id) -> R<bool> {
        Ok(false)
    }
    fn load_blob_version(&self, _result: &CReaderRequestResult, _blob_id: &CBlob_id) -> R<bool> {
        Ok(false)
    }
    fn load_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        self.load_chunk(result, blob_id, kMain_ChunkId)
    }
    fn load_chunk(&self, _result: &CReaderRequestResult, _blob_id: &CBlob_id, _chunk_id: TChunkId) -> R<bool> {
        Ok(false)
    }
}
