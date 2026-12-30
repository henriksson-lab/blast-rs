//! util/compress/stream_util: `CDecompressIStream` for the methods that BLAST uses, and `CCompressOStream` for gzip files.
//!
//! Compressed data has the same content as the original's, but not the same bytes: the compression is that of `zlib-rs`.
use super::bzip2::CBZip2Decompressor;
use super::streambuf::CCompressionStreambuf;
use super::zlib::CZipDecompressor;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::{CNcbiIstream, CNcbiIstreamRef, CNcbiOstream};
use flate2::Compression;
use flate2::write::GzEncoder;
use std::io::{Read, Write};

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
pub fn decompress_istream(file: impl Read + Send + 'static, method: EMethod) -> Result<CNcbiIstream, CException> {
    Ok(match method {
        EMethod::eBZip2 => CNcbiIstream::new(Box::new(CCompressionStreambuf::new(file, Box::new(CBZip2Decompressor::default())))),
        EMethod::eGZipFile => CNcbiIstream::new(Box::new(CCompressionStreambuf::new(file, Box::new(CZipDecompressor::default())))),
        EMethod::eZstd => NCBI_THROW!(CCompressionException, eCompression, "ZSTD compression is not available"),
    })
}

/// The buffer of a stream as a source, for `CDecompressIStream(stream, method)`
pub struct SStreamReader(pub CNcbiIstreamRef);

impl Read for SStreamReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        Ok(self.0.sgetn(buf))
    }
}

/// A stream as a destination
struct SStreamWriter(CNcbiOstream);

impl Write for SStreamWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.write(buf);
        if self.0.good() { Ok(buf.len()) } else { Err(std::io::Error::other("the stream has failed")) }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.flush();
        Ok(())
    }
}

/// `CCompressOStream(stream, eGZipFile)`. The end of the file is written when the last copy of the stream is dropped.
pub fn compress_ostream(stream: CNcbiOstream) -> CNcbiOstream {
    CNcbiOstream::new(Box::new(GzEncoder::new(SStreamWriter(stream), Compression::default())))
}
