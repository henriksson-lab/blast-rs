//! util/compress/streambuf: `CCompressionStreambuf` for reading.
//!
//! An `std::ios_base::failure` that it throws is an `std::io::Error` with `SIosFailure`, which `CNcbiIstream` knows.
use super::EStatus::*;
use super::{CCompressionProcessor, EStatus, kCompressionDefaultBufSize};
use crate::corelib::ncbistre::SIosFailure;
use std::io::Read;

/// `CCompressionStreamProcessor::EState`
#[derive(Clone, Copy, PartialEq, Eq)]
enum EState {
    eActive,
    eFinalize,
}
use EState::*;

pub struct CCompressionStreambuf<R> {
    m_Stream: R,
    m_Processor: Box<dyn CCompressionProcessor>,
    m_InBuf: Box<[u8]>,
    /// unprocessed data in `m_InBuf`
    m_Begin: usize,
    m_End: usize,
    m_OutBuf: Box<[u8]>,
    /// `gptr()` and `egptr()`
    m_Get: usize,
    m_GetEnd: usize,
    m_LastStatus: EStatus,
    m_State: EState,
}

fn throw_failure<T>() -> std::io::Result<T> {
    Err(std::io::Error::other(SIosFailure))
}

impl<R: Read> CCompressionStreambuf<R> {
    pub fn new(stream: R, processor: Box<dyn CCompressionProcessor>) -> Self {
        CCompressionStreambuf {
            m_Stream: stream,
            m_Processor: processor,
            m_InBuf: vec![0; kCompressionDefaultBufSize].into(),
            m_Begin: 0,
            m_End: 0,
            m_OutBuf: vec![0; kCompressionDefaultBufSize].into(),
            m_Get: 0,
            m_GetEnd: 0,
            m_LastStatus: eStatus_Success,
            m_State: eActive,
        }
    }

    /// `Flush(eRead)`
    fn x_flush(&mut self) -> std::io::Result<()> {
        // Check processor's status
        if self.m_LastStatus == eStatus_Error {
            return throw_failure();
        }
        if self.m_LastStatus == eStatus_EndOfData {
            return Ok(());
        }
        loop {
            // Get pointer to the free space in the buffer
            let buf = &mut self.m_OutBuf[self.m_GetEnd..];
            let mut out_available = 0;
            // Get remaining data from processor
            self.m_LastStatus = if self.m_State == eFinalize { self.m_Processor.finish(buf, &mut out_available) } else { self.m_Processor.flush(buf, &mut out_available) };
            // Check on error
            if self.m_LastStatus == eStatus_Error {
                return throw_failure();
            }
            self.m_GetEnd += out_available;
            if !(self.m_LastStatus == eStatus_Repeat || (out_available != 0 && matches!(self.m_LastStatus, eStatus_Success | eStatus_Overflow))) {
                return Ok(());
            }
        }
    }

    fn process_stream_read(&mut self) -> std::io::Result<bool> {
        // End of stream has been detected
        if self.m_LastStatus == eStatus_EndOfData {
            return Ok(false);
        }
        // Flush remaining data from compression stream if it has finalized
        if self.m_State == eFinalize {
            self.x_flush()?;
            return Ok(true);
        }

        // Put data into the (de)compressor until there is something in the output buffer
        loop {
            let mut in_available = 0;
            let mut out_available = 0;
            let in_len;

            // Refill the output buffer if necessary
            if self.m_LastStatus != eStatus_Overflow {
                // Refill the input buffer if necessary
                if self.m_Begin == self.m_End {
                    let n_read = loop {
                        match self.m_Stream.read(&mut self.m_InBuf) {
                            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                            // an error of the file ends it, as for `std::filebuf`
                            r => break r.unwrap_or(0),
                        }
                    };
                    if n_read == 0 {
                        // We can't read more of data. Automatically 'finalize' (de)compressor.
                        self.m_State = eFinalize;
                        self.x_flush()?;
                        return Ok(true);
                    }
                    // Update the input buffer pointers
                    self.m_Begin = 0;
                    self.m_End = n_read;
                }
                // Process next data portion
                in_len = self.m_End - self.m_Begin;
                self.m_LastStatus = self.m_Processor.process(Some(&self.m_InBuf[self.m_Begin..self.m_End]), &mut self.m_OutBuf[self.m_GetEnd..], &mut in_available, &mut out_available);
            } else {
                // Check available space in the output buffer
                if self.m_GetEnd == self.m_OutBuf.len() {
                    return Ok(false);
                }
                // Get unprocessed data size
                in_len = self.m_End - self.m_Begin;
                in_available = in_len;
                self.m_LastStatus = self.m_Processor.flush(&mut self.m_OutBuf[self.m_GetEnd..], &mut out_available);
            }
            // Check on error / small output buffer
            if self.m_LastStatus == eStatus_Error {
                return throw_failure();
            }
            // Update pointer to an unprocessed data
            if self.m_LastStatus == eStatus_EndOfData {
                self.m_State = eFinalize;
            }
            self.m_Begin += in_len - in_available;
            // Update the get's pointers
            self.m_GetEnd += out_available;
            if self.m_LastStatus == eStatus_EndOfData && out_available == 0 {
                return Ok(false);
            }
            if out_available != 0 {
                return Ok(true);
            }
        }
    }
}

/// `underflow()` and `xsgetn()`
impl<R: Read> Read for CCompressionStreambuf<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.m_Get == self.m_GetEnd {
            (self.m_Get, self.m_GetEnd) = (0, 0);
            while self.m_GetEnd == 0 {
                if !self.process_stream_read()? {
                    return Ok(0);
                }
            }
        }
        let n = buf.len().min(self.m_GetEnd - self.m_Get);
        buf[..n].copy_from_slice(&self.m_OutBuf[self.m_Get..self.m_Get + n]);
        self.m_Get += n;
        Ok(n)
    }
}
