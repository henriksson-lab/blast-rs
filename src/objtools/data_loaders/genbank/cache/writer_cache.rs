//! objtools/data_loaders/genbank/cache/writer_cache: saves what other readers loaded in a cache on disk.
//!
//! As there is no cache, see `reader_cache`, it is never asked to: the dispatcher only uses a writer that `CanWrite`.
use super::reader_cache::s_initialize_cache;
use crate::corelib::ncbi_config::{TNode, TParamTree};
use crate::corelib::ncbiexpt::CException;

pub struct CCacheWriter;

impl CCacheWriter {
    pub fn initialize_cache(&self, params: Option<(&TParamTree, TNode)>) -> Result<(), CException> {
        s_initialize_cache(params)
    }
}
