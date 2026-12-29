//! util/compress/bzip2: `CBZip2Decompressor` without flags. Left out: compression, files and other flags.
use super::EStatus::*;
use super::{CCompressionProcessor, EStatus, err_compress};
use crate::corelib::string;
use bzip2::{Decompress, Error, Status};

const BZ_OK: i32 = 0;
const BZ_STREAM_END: i32 = 4;
const BZ_SEQUENCE_ERROR: i32 = -1;
const BZ_PARAM_ERROR: i32 = -2;
const BZ_MEM_ERROR: i32 = -3;
const BZ_DATA_ERROR: i32 = -4;
const BZ_DATA_ERROR_MAGIC: i32 = -5;

/// `CBZip2Compression::GetBZip2ErrorDescription`
fn get_bzip2_error_description(errcode: i32) -> &'static str {
    match errcode {
        BZ_SEQUENCE_ERROR => "Incorrect dunction calls sequence",
        BZ_PARAM_ERROR => "Incorrect parameter",
        BZ_MEM_ERROR => "Memory allocation failed",
        BZ_DATA_ERROR => "Data integrity error",
        BZ_DATA_ERROR_MAGIC => "'Magic' leading bytes are missed",
        _ => "",
    }
}

pub struct CBZip2Decompressor {
    m_Stream: Decompress,
    m_ErrorCode: i32,
}

impl Default for CBZip2Decompressor {
    fn default() -> Self {
        CBZip2Decompressor { m_Stream: Decompress::new(false), m_ErrorCode: BZ_OK }
    }
}

impl CBZip2Decompressor {
    fn format_error_message(&self, where_: &str) -> string {
        let code = self.m_ErrorCode;
        format!("[{where_}]  {};  error code = {code}, number of processed bytes = {}.", get_bzip2_error_description(code), self.m_Stream.total_in()).into_bytes()
    }
}

impl CCompressionProcessor for CBZip2Decompressor {
    fn process(&mut self, in_buf: Option<&[u8]>, out_buf: &mut [u8], in_avail: &mut usize, out_avail: &mut usize) -> EStatus {
        *out_avail = 0;
        if out_buf.is_empty() {
            return eStatus_Overflow;
        }
        let in_buf = in_buf.unwrap_or_default();
        let (total_in, total_out) = (self.m_Stream.total_in(), self.m_Stream.total_out());
        let errcode = match self.m_Stream.decompress(in_buf, out_buf) {
            Ok(Status::StreamEnd) => BZ_STREAM_END,
            Ok(Status::MemNeeded) => BZ_MEM_ERROR,
            Ok(_) => BZ_OK,
            Err(Error::Sequence) => BZ_SEQUENCE_ERROR,
            Err(Error::Data) => BZ_DATA_ERROR,
            Err(Error::DataMagic) => BZ_DATA_ERROR_MAGIC,
            Err(Error::Param) => BZ_PARAM_ERROR,
        };
        self.m_ErrorCode = errcode;
        *in_avail = in_buf.len() - (self.m_Stream.total_in() - total_in) as usize;
        *out_avail = (self.m_Stream.total_out() - total_out) as usize;

        match errcode {
            BZ_OK => return eStatus_Success,
            BZ_STREAM_END => return eStatus_EndOfData,
            _ => {}
        }
        err_compress(32, &self.format_error_message("CBZip2Decompressor::Process"));
        eStatus_Error
    }

    /// The mode is only unknown before `process()` was called.
    fn flush(&mut self, _out_buf: &mut [u8], _out_avail: &mut usize) -> EStatus {
        if self.m_Stream.total_in() == 0 { eStatus_Error } else { eStatus_Success }
    }

    fn finish(&mut self, _out_buf: &mut [u8], _out_avail: &mut usize) -> EStatus {
        // no fAllowEmptyData
        if self.m_Stream.total_in() == 0 { eStatus_Error } else { eStatus_EndOfData }
    }
}
