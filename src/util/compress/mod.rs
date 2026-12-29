//! util/compress: decompression of input files.
//!
//! What the bundled zlib and libbzip2 do in the original (`inflate`, `BZ2_bzDecompress`) the crates `flate2`, with
//! zlib-rs, and `bzip2`, with libbz2-rs, do here. Left out: compression, other methods, and archives.
pub mod bzip2;
pub mod stream_util;
pub mod streambuf;
pub mod zlib;

/// `CCompressionProcessor::EStatus`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EStatus {
    /// Everything is fine, no errors occurred
    eStatus_Success,
    /// Special case of eStatus_Success. Logical end of (compressed) stream is detected, no errors occurred.
    /// All subsequent inquiries about data processing should be ignored.
    eStatus_EndOfData,
    /// Error has occurred. The error code can be acquired by GetErrorCode().
    eStatus_Error,
    /// Output buffer overflow - not enough output space. Buffer must be emptied and the last action repeated.
    eStatus_Overflow,
    /// Special value. Just need to repeat last action.
    eStatus_Repeat,
}

/// `CCompressionProcessor`. `None` as input is the null pointer.
pub trait CCompressionProcessor: Send {
    /// How much of the input is left, and how much was written to `out_buf`, go to the last two arguments.
    fn process(&mut self, in_buf: Option<&[u8]>, out_buf: &mut [u8], in_avail: &mut usize, out_avail: &mut usize) -> EStatus;
    fn flush(&mut self, out_buf: &mut [u8], out_avail: &mut usize) -> EStatus;
    fn finish(&mut self, out_buf: &mut [u8], out_avail: &mut usize) -> EStatus;
}

/// `kCompressionDefaultBufSize`
pub const kCompressionDefaultBufSize: usize = 16 * 1024;

/// `NCBI_ERRCODE_X` of `Util_Compress`
const NCBI_ERRCODE_Util_Compress: i32 = 210;

/// `ERR_COMPRESS(subcode, message)`
fn err_compress(subcode: i32, message: &[u8]) {
    use crate::corelib::ncbidiag::{eDiag_Warning, err_post_x};
    err_post_x(NCBI_ERRCODE_Util_Compress, subcode, eDiag_Warning, message);
}
