//! util/compress/zlib: `CZipDecompressor` with the flags `fGZip`.
//!
//! Left out: compression, files, other flags, and dictionaries. As the original it doesn't look at the checksum at the end
//! of a gzip member.
use super::EStatus::*;
use super::{CCompressionProcessor, EStatus, err_compress};
use crate::corelib::string;
use flate2::{Decompress, FlushDecompress, Status};

const Z_OK: i32 = 0;
const Z_STREAM_END: i32 = 1;
const Z_NEED_DICT: i32 = 2;
const Z_DATA_ERROR: i32 = -3;
const Z_BUF_ERROR: i32 = -5;

/// `zError`
fn z_error(errcode: i32) -> &'static str {
    match errcode {
        Z_NEED_DICT => "need dictionary",
        Z_STREAM_END => "stream end",
        Z_DATA_ERROR => "data error",
        Z_BUF_ERROR => "buffer error",
        _ => "",
    }
}

/// Maximum size of gzip header
const kMaxHeaderSize: usize = 1024 * 4;

const gz_magic: [u8; 2] = [0x1f, 0x8b];
const Z_DEFLATED: u8 = 8;
/// bit 1 set: header CRC present
const HEAD_CRC: u8 = 0x02;
/// bit 2 set: extra field present
const EXTRA_FIELD: u8 = 0x04;
/// bit 3 set: original file name present
const ORIG_NAME: u8 = 0x08;
/// bit 4 set: file comment present
const COMMENT: u8 = 0x10;
/// bits 5..7: reserved
const RESERVED: u8 = 0xE0;

/// Returns length of gzip header if it exist or 0 otherwise.
fn s_check_gzip_header(buf: &[u8]) -> usize {
    let src_len = buf.len();
    // .gz header cannot be less than 10 bytes
    if src_len < 10 {
        return 0;
    }
    // Check the gzip magic header
    if buf[..2] != gz_magic {
        return 0;
    }
    let method = buf[2];
    let flags = buf[3];
    if method != Z_DEFLATED || flags & RESERVED != 0 {
        return 0;
    }
    // Header length: gz_magic (2) + method (1) + flags (1) + time, xflags and OS code (6)
    let mut header_len = 10;

    // Skip the extra fields
    if flags & EXTRA_FIELD != 0 {
        if header_len + 2 > src_len {
            return 0;
        }
        let len = buf[header_len] as usize + ((buf[header_len + 1] as usize) << 8);
        header_len += 2 + len;
    }
    let skip_string = |header_len: &mut usize| {
        while *header_len < src_len {
            *header_len += 1;
            if buf[*header_len - 1] == 0 {
                break;
            }
        }
    };
    // Skip the original file name
    if flags & ORIG_NAME != 0 {
        skip_string(&mut header_len);
    }
    // Skip the file comment
    if flags & COMMENT != 0 {
        skip_string(&mut header_len);
    }
    // Skip the header CRC
    if flags & HEAD_CRC != 0 {
        header_len += 2;
    }
    if header_len > src_len {
        return 0;
    }
    header_len
}

pub struct CZipDecompressor {
    m_Stream: Decompress,
    m_ErrorCode: i32,
    /// `GetProcessedSize()`
    m_ProcessedSize: usize,
    /// TRUE if needed to check to file header
    m_NeedCheckHeader: bool,
    /// TRUE if data being decompressed is in gzip format
    m_IsGZ: bool,
    /// Number of bytes to skip from input stream. Used to process concatenated .gz files only
    m_SkipInput: usize,
    /// Buffer to cache small pieces of data
    m_Cache: Vec<u8>,
}

impl Default for CZipDecompressor {
    fn default() -> Self {
        CZipDecompressor { m_Stream: Decompress::new(true), m_ErrorCode: Z_OK, m_ProcessedSize: 0, m_NeedCheckHeader: true, m_IsGZ: false, m_SkipInput: 0, m_Cache: Vec::with_capacity(kMaxHeaderSize) }
    }
}

impl CZipDecompressor {
    /// Without `fCheckFileHeader` and `fAllowConcatenatedGZip`, which are what `CCompressStream` sets for files: for data of zlib
    pub fn without_file_header() -> Self {
        CZipDecompressor { m_NeedCheckHeader: false, ..Default::default() }
    }

    fn format_error_message(&self, where_: &str, pos: usize) -> string {
        let pos = if pos == 0 { self.m_Stream.total_in() as usize } else { pos };
        let code = self.m_ErrorCode;
        format!("[{where_}]  {};  error code = {code}, number of processed bytes = {pos}.", z_error(code)).into_bytes()
    }

    /// `inflate(STREAM, Z_SYNC_FLUSH)`; gives how much of the input and of the output buffer is left too.
    fn inflate(stream: &mut Decompress, next_in: &[u8], next_out: &mut [u8]) -> (i32, usize, usize) {
        let (total_in, total_out) = (stream.total_in(), stream.total_out());
        let errcode = match stream.decompress(next_in, next_out, FlushDecompress::Sync) {
            Ok(Status::Ok) => Z_OK,
            Ok(Status::BufError) => Z_BUF_ERROR,
            Ok(Status::StreamEnd) => Z_STREAM_END,
            Err(e) if e.needs_dictionary().is_some() => Z_NEED_DICT,
            Err(_) => Z_DATA_ERROR,
        };
        let avail_in = next_in.len() - (stream.total_in() - total_in) as usize;
        let avail_out = next_out.len() - (stream.total_out() - total_out) as usize;
        (errcode, avail_in, avail_out)
    }
}

impl CCompressionProcessor for CZipDecompressor {
    fn process(&mut self, in_buf: Option<&[u8]>, out_buf: &mut [u8], in_avail: &mut usize, out_avail: &mut usize) -> EStatus {
        *out_avail = 0;
        if out_buf.is_empty() {
            return eStatus_Overflow;
        }
        let mut x_in_buf = in_buf.unwrap_or_default();

        // Skip some input bytes if necessary (concatenated gzip-files only)
        if self.m_SkipInput != 0 {
            if !self.m_Cache.is_empty() {
                let n = self.m_Cache.len().min(self.m_SkipInput);
                self.m_Cache.drain(..n);
                self.m_SkipInput -= n;
                self.m_ProcessedSize += n;
            }
            if self.m_SkipInput != 0 {
                let n = x_in_buf.len().min(self.m_SkipInput);
                x_in_buf = &x_in_buf[n..];
                self.m_SkipInput -= n;
                self.m_ProcessedSize += n;
                if self.m_SkipInput != 0 {
                    *in_avail = x_in_buf.len();
                    *out_avail = 0;
                    return eStatus_Success;
                }
            }
        }

        // Check file header
        if self.m_NeedCheckHeader {
            if in_buf.is_none() && self.m_Cache.is_empty() {
                // Possible call from Flush() or Finish()
                *in_avail = 0;
                *out_avail = 0;
                return eStatus_Success;
            }
            if in_buf.is_some() && self.m_Cache.len() < kMaxHeaderSize {
                // Cache all data until whole header is not in the buffer.
                let n = (kMaxHeaderSize - self.m_Cache.len()).min(x_in_buf.len());
                self.m_Cache.extend_from_slice(&x_in_buf[..n]);
                x_in_buf = &x_in_buf[n..];
                if self.m_Cache.len() < kMaxHeaderSize {
                    // Data block is very small and was cached. Need to wait next call.
                    *in_avail = 0;
                    *out_avail = 0;
                    return eStatus_Success;
                }
            }
            // Check gzip header
            let header_len = s_check_gzip_header(&self.m_Cache);
            debug_assert!(header_len < kMaxHeaderSize);
            // Skip the header
            if header_len != 0 {
                self.m_Cache.drain(..header_len);
                self.m_ProcessedSize += header_len;
                self.m_IsGZ = true;
            }
            // "window bits" is passed < 0 to tell that there is no zlib header (raw deflate data).
            self.m_Stream = Decompress::new(!self.m_IsGZ);
            self.m_ErrorCode = Z_OK;
            // Already skipped, or we don't have header here
            self.m_NeedCheckHeader = false;
        }

        // Try to decompress data: the cached ones first, then the user buffer
        let from_cache = !self.m_Cache.is_empty();
        let next_in = if from_cache { &self.m_Cache[..] } else { x_in_buf };
        let old_avail_in = next_in.len();
        let (mut errcode, mut avail_in, avail_out) = Self::inflate(&mut self.m_Stream, next_in, out_buf);

        self.m_ErrorCode = errcode;
        if errcode == Z_STREAM_END && self.m_IsGZ {
            // Decompression is done, but for .gz the input may have more members: skip 8 bytes (CRC32 and length) first
            if avail_in < 8 {
                self.m_SkipInput = 8 - avail_in;
                avail_in = 0;
            } else {
                avail_in -= 8;
            }
            // fAllowConcatenatedGZip
            self.m_NeedCheckHeader = true;
            errcode = Z_OK;
        }
        // Update count of processed data
        self.m_ProcessedSize += old_avail_in - avail_in;
        if from_cache {
            self.m_Cache.drain(..old_avail_in - avail_in);
            *in_avail = x_in_buf.len();
        } else {
            *in_avail = avail_in;
        }
        if self.m_SkipInput != 0 {
            // Skip some bytes in the input, if present
            debug_assert!(self.m_Cache.is_empty());
            let n = (*in_avail).min(self.m_SkipInput);
            *in_avail -= n;
            self.m_SkipInput -= n;
            self.m_ProcessedSize += n;
        }
        *out_avail = out_buf.len() - avail_out;

        match errcode {
            Z_OK => {
                if from_cache && avail_in > 0 && *out_avail == 0 {
                    return if self.m_NeedCheckHeader { eStatus_Repeat } else { eStatus_Overflow };
                }
                return eStatus_Success;
            }
            Z_STREAM_END => return eStatus_EndOfData,
            _ => {}
        }
        err_compress(70, &self.format_error_message("CZipDecompressor::Process", self.m_ProcessedSize));
        eStatus_Error
    }

    fn flush(&mut self, out_buf: &mut [u8], out_avail: &mut usize) -> EStatus {
        self.process(None, out_buf, &mut 0, out_avail)
    }

    fn finish(&mut self, out_buf: &mut [u8], out_avail: &mut usize) -> EStatus {
        if self.m_ProcessedSize == 0 && self.m_Cache.is_empty() {
            // no fAllowEmptyData
            return eStatus_Error;
        }
        let status = self.process(None, out_buf, &mut 0, out_avail);
        if status == eStatus_Success && *out_avail == 0 {
            return eStatus_EndOfData;
        }
        status
    }
}

/// `CZipCompression::DecompressBuffer` without `fCheckFileHeader`: none after an error, which was reported
pub fn decompress_buffer(src_buf: &[u8], dst_size: usize) -> Option<Vec<u8>> {
    let mut z = CZipDecompressor::without_file_header();
    if src_buf.is_empty() {
        err_compress(55, b"[CZipCompression::DecompressBuffer]  bad argument;  error code = -2, number of processed bytes = 0.");
        return None;
    }
    let mut dst_buf = vec![0; dst_size];
    let (mut processed, mut written) = (0, 0);
    loop {
        let (errcode, avail_in, avail_out) = CZipDecompressor::inflate(&mut z.m_Stream, &src_buf[processed..], &mut dst_buf[written..]);
        processed = src_buf.len() - avail_in;
        written = dst_size - avail_out;
        z.m_ErrorCode = errcode;
        match errcode {
            Z_OK => {}
            Z_STREAM_END => break,
            _ => {
                err_compress(59, &z.format_error_message("CZipCompression::DecompressBuffer", processed));
                return None;
            }
        }
    }
    dst_buf.truncate(written);
    Some(dst_buf)
}
