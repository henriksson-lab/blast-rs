//! util/compress/stream_util: `CDecompressIStream` for the methods that BLAST uses.
use super::bzip2::CBZip2Decompressor;
use super::streambuf::CCompressionStreambuf;
use super::zlib::CZipDecompressor;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiIstream;
use std::fs::File;

pub struct CCompressionException;
impl CCompressionException {
    pub const eCompression: i32 = 0;
}

/// `CCompressStream::EMethod`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EMethod {
    eBZip2,
    eGZipFile,
    /// Zstandard, which isn't in NCBI's released programs either
    eZstd,
}

/// `CDecompressIStream(CNcbiIstream(file), method)`
pub fn decompress_istream(file: File, method: EMethod) -> Result<CNcbiIstream, CException> {
    Ok(match method {
        EMethod::eBZip2 => CNcbiIstream::new(Box::new(CCompressionStreambuf::new(file, Box::new(CBZip2Decompressor::default())))),
        EMethod::eGZipFile => CNcbiIstream::new(Box::new(CCompressionStreambuf::new(file, Box::new(CZipDecompressor::default())))),
        EMethod::eZstd => NCBI_THROW!(CCompressionException, eCompression, "ZSTD compression is not available"),
    })
}
