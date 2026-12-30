//! objtools/data_loaders/genbank
pub mod blob_id;
pub mod dispatcher;
pub mod gbloader;
pub mod gbnative;
pub mod id2;
#[path = "impl/mod.rs"]
pub mod r#impl;
pub mod processors;
pub mod reader;
pub mod reader_id2_base;
pub mod reader_service;
pub mod reader_snp;
pub mod request_result;
pub mod wgsmaster;
