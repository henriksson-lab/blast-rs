//! serial/rpcbase: a client that asks a server for an object with another one, by HTTP.
//!
//! Only the binary ASN.1 format, which all of BLAST's clients use. Left out: what BLAST's clients have no use for: affinities, additional
//! arguments, connecting in the background, and cancelling.
use super::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use super::objostrasnb::CObjectOStreamAsnBinary;
use super::{CSerialException, CSerialObject};
use crate::connect::ncbi_conn_stream::*;
use crate::connect::ncbi_connutil::*;
use crate::connect::ncbi_connection::conn_set_timeout;
use crate::connect::ncbi_core::{EIO_Status, eIO_InvalidArg, eIO_ReadWrite, eIO_Success};
use crate::connect::ncbi_http_connector::*;
use crate::connect::ncbi_server_info::fSERV_Any;
use crate::connect::ncbi_service::fSERV_DelayOpen;
use crate::connect::ncbi_service_connector::SSERVICE_Extra;
use crate::connect::ncbi_types::*;
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::CCoreException;
use crate::corelib::ncbi_param::get_env;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CIOException;
use crate::corelib::ncbitime::CTimeSpan;
use crate::corelib::string;
use crate::util::retry_ctx::*;
use crate::{NCBI_THROW, STR};
use core::marker::PhantomData;
use core::time::Duration;
use std::sync::{Arc, Mutex, MutexGuard};

/// `NCBI_USE_ERRCODE_X`
const Serial_RPCClient: i32 = 817;

pub struct CRPCClientException;
impl CRPCClientException {
    /// Request (or retry) failed.
    pub const eFailed: i32 = 1;
    /// Failed to send request arguments.
    pub const eArgs: i32 = 2;
}

fn s_get_config_string(service: &str, variable: &str) -> string {
    if service.is_empty() || variable.is_empty() {
        return string::new();
    }
    let env_var = format!("{service}__RPC_CLIENT__{variable}").to_ascii_uppercase();
    let str = get_env(env_var.as_bytes());
    if !str.is_empty() {
        return str;
    }
    match CNcbiApplicationAPI::instance() {
        Some(app) => app.get_config().get(format!("{service}.rpc_client").as_bytes(), variable.as_bytes()),
        None => string::new(),
    }
}

fn s_get_try_limit(service: &str) -> u32 {
    let str = s_get_config_string(service, "max_try");
    if !str.is_empty() {
        match NStr::string_to_uint(&str, 0, 10) {
            Ok(ret) if ret > 0 => return ret,
            Ok(_) => {}
            Err(_) => err_post(eDiag_Warning, &STR!("Bad ", service, "/max_try value: ", str)),
        }
    }
    3
}

fn s_get_retry_delay(service: &str) -> f64 {
    let str = s_get_config_string(service, "retry_delay");
    if !str.is_empty() {
        match NStr::string_to_double(&str, 0) {
            Ok(sec) => return if sec > 0.0 { sec } else { 0.0 },
            Err(_) => err_post(eDiag_Warning, &STR!("Bad ", service, "/retry_delay value: ", str)),
        }
    }
    0.0
}

const kContentTypeHeader: &str = "Content-Type: x-ncbi-data/x-asn-binary\r\n";

/// `CRPCClient<TRequest, TReply>`
pub struct CRPCClient<TRequest, TReply> {
    m_Stream: Option<CReplyStream>,
    /// The stream's callback writes to it
    m_RetryCtx: Arc<Mutex<CHttpRetryContext>>,
    m_Service: &'static str,
    /// in seconds
    m_RetryDelay: f64,
    m_TryCount: u32,
    m_TryLimit: u32,
    /// `kDefaultTimeout` if there is none
    m_Timeout: Option<STimeout>,
    m_Types: PhantomData<(TRequest, TReply)>,
}

fn sx_parse_header(ctx: &Mutex<CHttpRetryContext>, http_header: &[u8]) -> EHTTP_HeaderParse {
    if let Err(e) = x_lock(ctx).parse_header(http_header) {
        err_post_exception(&e);
        return eHTTP_HeaderError;
    }
    // Always read response body - normal content or error.
    eHTTP_HeaderContinue
}

/// It must not be locked when the stream is used
fn x_lock(ctx: &Mutex<CHttpRetryContext>) -> MutexGuard<'_, CHttpRetryContext> {
    ctx.lock().unwrap_or_else(|e| e.into_inner())
}

/// The connection, and what was read from it but isn't used yet: `CIStreamBuffer`
struct CReplyStream {
    conn: CConn_IOStream,
    buffer: Vec<u8>,
    pos: usize,
}

impl CReplyStream {
    fn new(conn: CConn_IOStream) -> Self {
        CReplyStream { conn, buffer: Vec::new(), pos: 0 }
    }

    /// Fills `buf`; false at the end
    fn read(&mut self, mut buf: &mut [u8]) -> bool {
        while !buf.is_empty() {
            if self.pos == self.buffer.len() {
                self.pos = 0;
                self.buffer.resize(16384, 0);
                let n = self.conn.readsome(&mut self.buffer);
                self.buffer.truncate(n);
                if n == 0 {
                    return false;
                }
            }
            let n = buf.len().min(self.buffer.len() - self.pos);
            buf[..n].copy_from_slice(&self.buffer[self.pos..self.pos + n]);
            self.pos += n;
            buf = &mut buf[n..];
        }
        true
    }
}

/// Reads the bytes of one object, of whatever type
fn x_read_object_data(stream: &mut CReplyStream) -> Result<Vec<u8>, CException> {
    let mut data = Vec::new();
    let mut depth = 0;
    loop {
        let tag = x_read_byte(stream, &mut data)?;
        if data.len() == 1 && tag & 0x20 == 0 {
            // a reply is always a constructed type; otherwise there may be no more to read
            NCBI_THROW!(CSerialException, eFormatError, "unexpected tag");
        }
        if tag & 0x1F == 0x1F {
            while x_read_byte(stream, &mut data)? & 0x80 != 0 {}
        }
        let first = x_read_byte(stream, &mut data)?;
        if first == 0x80 {
            // indefinite length: up to a tag of 0
            depth += 1;
            continue;
        }
        let mut length = first as usize;
        if first > 0x80 {
            length = 0;
            for _ in 0..first & 0x7F {
                let byte = x_read_byte(stream, &mut data)?;
                if length >> (usize::BITS - 8) != 0 {
                    NCBI_THROW!(CSerialException, eOverflow, "length overflow");
                }
                length = length << 8 | byte as usize;
            }
        }
        if tag == 0 && first == 0 {
            depth -= 1;
        } else {
            let mut buf = [0; 16384];
            while length != 0 {
                let part = length.min(buf.len());
                if !stream.read(&mut buf[..part]) {
                    NCBI_THROW!(CSerialException, eEOF, "end of file");
                }
                data.extend(&buf[..part]);
                length -= part;
            }
        }
        if depth <= 0 {
            return Ok(data);
        }
    }
}

fn x_read_byte(stream: &mut CReplyStream, data: &mut Vec<u8>) -> Result<u8, CException> {
    let mut byte = [0];
    if !stream.read(&mut byte) {
        NCBI_THROW!(CSerialException, eEOF, "end of file");
    }
    data.push(byte[0]);
    Ok(byte[0])
}

impl<TRequest: CSerialObject, TReply: CSerialObject> CRPCClient<TRequest, TReply> {
    pub fn new(service: &'static str) -> Self {
        CRPCClient {
            m_Stream: None,
            m_RetryCtx: Arc::default(),
            m_Service: service,
            m_RetryDelay: s_get_retry_delay(service),
            m_TryCount: 0,
            m_TryLimit: s_get_try_limit(service),
            m_Timeout: None,
            m_Types: PhantomData,
        }
    }

    pub fn set_service(&mut self, service: &'static str) {
        self.m_Service = service;
    }

    fn retry_ctx(&self) -> MutexGuard<'_, CHttpRetryContext> {
        x_lock(&self.m_RetryCtx)
    }

    fn x_parse_header(&self) -> FHTTP_ParseHeader<'static> {
        let ctx = self.m_RetryCtx.clone();
        Box::new(move |http_header, _server_error| sx_parse_header(&ctx, http_header))
    }

    /// `SetTimeout()` for reading and writing
    pub fn set_timeout(&mut self, timeout: STimeout) -> EIO_Status {
        self.m_Timeout = Some(timeout);
        match &mut self.m_Stream {
            Some(stream) => stream.conn.get_conn().map_or(eIO_InvalidArg, |conn| conn_set_timeout(conn, eIO_ReadWrite, timeout)),
            None => eIO_Success, // we've saved it, which is the best we can do...
        }
    }

    fn is_connected(&self) -> bool {
        self.m_Stream.as_ref().is_some_and(|s| s.conn.good())
    }

    pub fn connect(&mut self) -> Result<(), CException> {
        if self.is_connected() {
            return Ok(()); // already connected
        }
        self.x_connect()?;
        self.retry_ctx().m_NeedReconnect = false;
        Ok(())
    }

    pub fn disconnect(&mut self) {
        if self.is_connected() {
            self.m_Stream = None;
        }
    }

    pub fn reset(&mut self) -> Result<(), CException> {
        self.m_Stream = None;
        self.x_connect()
    }

    fn x_fill_conn_net_info(&self, net_info: &mut SConnNetInfo) -> Result<(), CException> {
        let args = self.retry_ctx().m_Args.clone();
        if let Some(args) = args
            && !conn_net_info_append_arg(net_info, &args, None)
        {
            NCBI_THROW!(CRPCClientException, eArgs, "Error sending retry context arguments");
        }
        Ok(())
    }

    fn x_connect(&mut self) -> Result<(), CException> {
        let timeout = self.m_Timeout.map_or(kDefaultTimeout, TTimeout::Finite);
        self.m_Stream = None;
        let url = self.retry_ctx().m_Url.clone();
        if let Some(url) = url {
            // x_ConnectURL
            let net_info = conn_net_info_create(b"").and_then(|mut net_info| conn_net_info_parse_url(&mut net_info, &url).then_some(net_info));
            let Some(mut net_info) = net_info else {
                NCBI_THROW!(CCoreException, eInvalidArg, STR!("Error parsing URL ", url));
            };
            self.x_fill_conn_net_info(&mut net_info)?;
            let flags = fHTTP_AutoReconnect | fHTTP_NoAutoRetry;
            let conn = CConn_IOStream::new_http(None, Some(&net_info), kContentTypeHeader, Some(self.x_parse_header()), None, flags, timeout)?;
            self.m_Stream = Some(CReplyStream::new(conn));
            return Ok(());
        }
        let service = self.m_Service.as_bytes();
        let Some(mut net_info) = conn_net_info_create(service) else {
            NCBI_THROW!(CRPCClientException, eArgs, "Unable to build connection parameters");
        };
        self.x_fill_conn_net_info(&mut net_info)?;
        // Install callback for parsing headers.
        let x_extra = SSERVICE_Extra { parse_header: Some(self.x_parse_header()), flags: fHTTP_NoAutoRetry, ..Default::default() };
        conn_net_info_override_user_header(&mut net_info, kContentTypeHeader);
        let conn = CConn_IOStream::new_service(service, fSERV_Any | fSERV_DelayOpen, Some(&net_info), x_extra, timeout)?;
        self.m_Stream = Some(CReplyStream::new(conn));
        Ok(())
    }

    /// One try. `None` if the server wants a retry
    fn x_try(&mut self, request: &[u8], request_name: &str) -> Result<Option<TReply>, CException> {
        self.connect()?; // No-op if already connected
        let ctx = self.retry_ctx().clone();
        let reply_stream = self.m_Stream.as_mut().expect("just connected");
        let stream = &mut reply_stream.conn;
        let mut ok = true;
        match ctx.m_ContentOverride {
            Some(content) => {
                if content != EContentOverride::eNoContent && ctx.is_set_content() {
                    stream.write(&ctx.m_Content);
                }
            }
            // by default re-send the original request
            None => ok = stream.write(request) && stream.flush(),
        }
        if !ok {
            NCBI_THROW!(CIOException, eWrite, "stream error");
        }
        stream.peek(); // send data, read response headers
        if !stream.good() && !stream.eof() {
            NCBI_THROW!(CRPCClientException, eFailed, STR!("Connection stream is in bad state ", request_name));
        }
        let mut reply = None;
        let content_override = x_lock(&self.m_RetryCtx).m_ContentOverride;
        if content_override == Some(EContentOverride::eFromResponse) {
            // store response content to send it with the next retry
            let content = stream.read_rest();
            x_lock(&self.m_RetryCtx).m_Content = content;
        } else {
            // read normal response
            let data = x_read_object_data(reply_stream)?;
            reply = Some(CObjectIStreamAsnBinary::new(&data, eFNP_Default).read::<TReply>()?);
        }
        // If reading reply succeeded and no retry was requested by the server, break.
        Ok(reply.filter(|_| !self.retry_ctx().m_NeedRetry))
    }

    /// `Ask()`
    pub fn ask(&mut self, request: &TRequest) -> Result<TReply, CException> {
        self.m_TryCount = 0;
        let request_name = format!("({})", TRequest::NAME);
        let mut out = CObjectOStreamAsnBinary::new(eFNP_Default);
        out.write(request)?;
        let request = out.into_bytes();

        // Reset headers from previous requests if any.
        self.retry_ctx().reset();
        let max_span = self.m_RetryDelay * self.m_TryLimit as f64;
        let mut span = max_span;
        let limit_by_time = self.m_RetryDelay != 0.0;
        let reply = loop {
            let diag_guard = CDiagCollectGuard::new(eDiag_Critical, ECollectAction::ePrintCapped);
            match self.x_try(&request, &request_name) {
                Ok(Some(reply)) => {
                    diag_guard.release(ECollectAction::ePrint);
                    break reply;
                }
                Ok(None) => {}
                // Some exceptions tend to correspond to transient glitches; the remainder, however, may as well get propagated immediately.
                Err(e) if e.is_a("CSerialException") || e.is_a("CIOException") => {}
                Err(e) => return Err(e),
            }

            // Retry request on exception or on explicit retry request from the server.

            // If using time limit, allow to make more than m_RetryLimit attempts if the server has set shorter delay.
            if !limit_by_time {
                self.m_TryCount += 1;
                if self.m_TryCount >= self.m_TryLimit {
                    diag_guard.release(ECollectAction::ePrint);
                    let tries = if self.m_TryCount == 1 { " try " } else { " tries " };
                    NCBI_THROW!(CRPCClientException, eFailed, STR!("Failed to receive reply after ", self.m_TryCount.to_string(), tries, request_name));
                }
            }
            let stop_reason = self.retry_ctx().m_StopReason.clone();
            if let Some(reason) = stop_reason {
                diag_guard.release(ECollectAction::ePrint);
                NCBI_THROW!(CRPCClientException, eFailed, STR!("Retrying request stopped by the server: ", reason, " ", request_name));
            }
            let delay = self.x_get_retry_delay(span);
            if delay > 0.0 {
                std::thread::sleep(Duration::from_secs_f64(delay));
                span -= delay;
                if limit_by_time && span <= 0.0 {
                    diag_guard.release(ECollectAction::ePrint);
                    let time = CTimeSpan::from_seconds(max_span)?.as_smart_string(0)?;
                    NCBI_THROW!(CRPCClientException, eFailed, STR!("Failed to receive reply in ", time, " ", request_name));
                }
            }
            // Always reconnect on retry.
            if let Err(e) = self.reset() {
                ncbi_report_exception_x(Serial_RPCClient, 1, &format!("CRPCClient_Base::Reset() {request_name}"), &e);
            }
        };
        // Reset retry context when done.
        self.retry_ctx().reset();
        // If there were any retries, force disconnect to prevent using old retry url, args etc. with the next request.
        if self.m_TryCount > 0 {
            self.disconnect();
        }
        Ok(reply)
    }

    fn x_get_retry_delay(&self, max_delay: f64) -> f64 {
        // If not set by the server, use local delay.
        let local = self.m_RetryDelay;
        match self.retry_ctx().m_Delay {
            None => local,
            // If local delay is not zero, we have to limit total retries time to max_delay.
            Some(delay) if local != 0.0 && delay > max_delay => max_delay,
            Some(delay) => delay,
        }
    }
}
