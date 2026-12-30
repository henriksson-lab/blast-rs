//! objtools/data_loaders/genbank/id2/reader_id2: the reader that asks the service ID2 for data.
//!
//! Left out: the plugin factory, see `gbnative`, output for debugging, and failures at random for tests.
use super::super::reader::*;
use super::super::reader_id2_base::*;
use super::super::reader_service::{CReaderServiceConnector, SConnInfo};
use crate::connect::ncbi_core::{eIO_Close, eIO_ReadWrite};
use crate::connect::ncbi_connection::conn_set_timeout;
use crate::connect::ncbi_conn_stream::CConn_IOStream;
use crate::connect::ncbi_types::*;
use crate::corelib::ncbi_config::CConfig;
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::id2::*;
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use crate::serial::objostrasnb::CObjectOStreamAsnBinary;
use crate::serial::CSerialObject;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, MutexGuard};

const DEFAULT_SERVICE: &str = "ID2";
const DEFAULT_NUM_CONN: i32 = 3;
const MAX_MT_CONN: i32 = 256;

type R<T> = Result<T, CException>;

pub struct CId2Reader {
    m_Base: CReaderBase,
    m_Id2Base: SId2ReaderBase,
    m_Connector: CReaderServiceConnector,
    m_Connections: Mutex<BTreeMap<TConn, Arc<Mutex<SConnInfo>>>>,
}

fn s_lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// `stream << MSerial_AsnBinary << packet << flush`
pub(in super::super) fn s_write(stream: &mut CConn_IOStream, packet: &impl CSerialObject) -> R<()> {
    let mut out = CObjectOStreamAsnBinary::new(eFNP_Default);
    out.write(packet)?;
    stream.write(&out.into_bytes());
    stream.flush();
    Ok(())
}

/// Reads the bytes of one object. Nothing after it is read, as there may be nothing for a long time.
/// False if the stream ends before the object does.
fn s_read_element(stream: &mut CConn_IOStream, data: &mut Vec<u8>) -> bool {
    let mut read = |data: &mut Vec<u8>, count: usize| -> Option<usize> {
        let start = data.len();
        // the length may be wrong
        let mut rest = count;
        while rest > 0 {
            let n = rest.min(1 << 20);
            let pos = data.len();
            data.resize(pos + n, 0);
            let got = stream.read(&mut data[pos..]);
            if got != n {
                data.truncate(pos + got);
                return None;
            }
            rest -= n;
        }
        Some(start)
    };
    // elements without a length that are open
    let mut depth = 0usize;
    let mut read_all = || loop {
        let start = read(data, 1)?;
        let tag = data[start];
        if tag & 0x1F == 0x1F {
            loop {
                let pos = read(data, 1)?;
                if data[pos] & 0x80 == 0 {
                    break;
                }
            }
        }
        let pos = read(data, 1)?;
        match data[pos] {
            0x80 => depth += 1,
            length if length < 0x80 => {
                read(data, length as usize)?;
                if tag == 0 && length == 0 {
                    depth = depth.saturating_sub(1);
                }
            }
            count => {
                let pos = read(data, (count & 0x7F) as usize)?;
                let length = data[pos..].iter().try_fold(0usize, |length, &x| length.checked_mul(256).map(|length| length | x as usize));
                match length.filter(|x| *x <= i32::MAX as usize) {
                    Some(length) => read(data, length)?,
                    // the reader will find this error
                    None => return Some(()),
                };
            }
        }
        if depth == 0 {
            return Some(());
        }
    };
    read_all().is_some()
}

/// `stream >> MSerial_AsnBinary >> reply`
pub(in super::super) fn s_read<T: CSerialObject>(stream: &mut CConn_IOStream) -> R<T> {
    let mut data = vec![];
    let complete = s_read_element(stream, &mut data);
    let mut in_ = CObjectIStreamAsnBinary::new(&data, eFNP_Default);
    if !complete && !stream.eof() {
        in_.set_bad();
    }
    in_.read()
}

impl CId2Reader {
    pub fn new(max_connections: i32) -> Self {
        let reader = Self::x_new(DEFAULT_SERVICE.into());
        // `SetMaximumConnections(max, default_max)`
        reader.set_maximum_connections(if max_connections == 0 { DEFAULT_NUM_CONN } else { max_connections });
        reader
    }

    fn x_new(service_name: string) -> Self {
        CId2Reader { m_Base: CReaderBase::new(), m_Id2Base: SId2ReaderBase::default(), m_Connector: CReaderServiceConnector::new(service_name), m_Connections: Mutex::default() }
    }

    pub fn from_params(conf: CConfig, driver_name: &str) -> R<Self> {
        let mut service_name = conf.get_string("service", b"");
        for (section, variable, env_var_name, default_value) in [
            ("GENBANK", "ID2_CGI_NAME", "GENBANK_ID2_CGI_NAME", ""),
            ("GENBANK", "ID2_SERVICE_NAME", "GENBANK_ID2_SERVICE_NAME", ""),
            ("NCBI", "SERVICE_NAME_ID2", "GENBANK_SERVICE_NAME_ID2", DEFAULT_SERVICE),
        ] {
            if service_name.is_empty() {
                service_name = g_get_config_string(section, variable, env_var_name, default_value);
            }
        }
        let mut reader = Self::x_new(service_name);
        reader.m_Connector.init_timeouts(conf, driver_name)?;
        let max_connections = reader.m_Base.init_params(conf, driver_name, DEFAULT_NUM_CONN)?;
        reader.set_maximum_connections(max_connections);
        Ok(reader)
    }

    pub fn set_preopen_connection(&mut self, preopen: bool) {
        self.m_Base.set_preopen_connection(preopen);
    }

    fn x_slot(&self, conn: TConn) -> Arc<Mutex<SConnInfo>> {
        s_lock(&self.m_Connections).entry(conn).or_insert_with(|| Arc::new(Mutex::new(SConnInfo::new()))).clone()
    }

    /// `x_GetConnection`: calls `f` with the stream, which is opened if there is none
    fn x_with_connection<T>(&self, conn: TConn, f: impl FnOnce(&mut SConnInfo) -> R<T>) -> R<T> {
        let slot = self.x_slot(conn);
        if s_lock(&slot).m_Stream.is_none() {
            self.open_connection(conn)?;
        }
        f(&mut s_lock(&slot))
    }

    fn x_init_connection(&self, stream: &mut CConn_IOStream) -> R<()> {
        let descr = |stream: &CConn_IOStream| self.m_Connector.get_conn_description(stream);
        // prepare init request
        let mut req = CID2_Request { request: CID2_Request_C_Request::e_Init(()).into(), ..Default::default() };
        x_set_context_data(&mut req)?;
        // that's it for now
        if let Err(exc) = s_write(stream, &CID2_Request_Packet(vec![req])) {
            let msg = STR!("failed to send init request: ", descr(stream));
            return Err(exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eConnectionFailed, "eConnectionFailed", msg));
        }
        if stream.bad() {
            NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("failed to send init request: ", descr(stream)));
        }

        // receive init reply
        let reply: CID2_Reply = s_read(stream)?;
        if stream.bad() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("failed to receive init reply: ", descr(stream)));
        }

        // check init reply
        let what = if reply.discard.is_some() {
            "'discard' is set: "
        } else if reply.error.is_some() {
            "'error' is set: "
        } else if reply.end_of_reply.is_none() {
            "'end-of-reply' is not set: "
        } else if !matches!(&reply.reply, CID2_Reply_C_Reply::e_Init(())) {
            "'reply' is not 'init': "
        } else {
            return Ok(());
        };
        NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("bad init reply: ", what, descr(stream)))
    }
}

impl CId2ReaderBase for CId2Reader {
    fn x_base(&self) -> &CReaderBase {
        &self.m_Base
    }

    fn x_id2_base(&self) -> &SId2ReaderBase {
        &self.m_Id2Base
    }

    fn x_get_maximum_connections_limit(&self) -> i32 {
        MAX_MT_CONN
    }

    fn x_add_slot(&self, conn: TConn) {
        self.x_slot(conn);
    }

    fn x_remove_slot(&self, conn: TConn) {
        s_lock(&self.m_Connections).remove(&conn);
    }

    fn x_disconnect(&self, conn: TConn, failed: bool) {
        let slot = self.x_slot(conn);
        let mut conn_info = s_lock(&slot);
        self.m_Connector.remember_if_bad(&mut conn_info);
        if conn_info.m_Stream.is_some() {
            self.m_Base.x_report_disconnect("CId2Reader", "ID2", conn, failed);
            conn_info.m_Stream = None;
        }
    }

    fn x_connect(&self, conn: TConn) -> R<()> {
        let mut conn_info = self.m_Connector.connect(0)?;
        let descr = |conn_info: &SConnInfo| conn_info.m_Stream.as_ref().map_or_else(|| b"NULL".to_vec(), |x| self.m_Connector.get_conn_description(x));
        let bad = |conn_info: &SConnInfo| conn_info.m_Stream.as_ref().is_none_or(|x| x.bad());
        if bad(&conn_info) {
            NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("cannot open connection: ", descr(&conn_info)));
        }

        if let Err(exc) = self.x_init_connection(conn_info.m_Stream.as_mut().unwrap()) {
            self.m_Connector.remember_if_bad(&mut conn_info);
            let msg = STR!("connection initialization failed: ", descr(&conn_info));
            return Err(exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eConnectionFailed, "eConnectionFailed", msg));
        }

        if bad(&conn_info) {
            NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("connection initialization failed: ", descr(&conn_info)));
        }

        conn_info.mark_as_good();
        let handle = conn_info.m_Stream.as_ref().unwrap().get_conn();
        let tmout = self.m_Connector.set_timeout_to();
        // no wait on close
        let close_tmout = STimeout { sec: 0, usec: 1 };
        unsafe {
            conn_set_timeout(handle, eIO_ReadWrite, &tmout);
            conn_set_timeout(handle, eIO_Close, &close_tmout);
        }
        *s_lock(&self.x_slot(conn)) = conn_info;
        Ok(())
    }

    fn x_conn_description(&self, conn: TConn) -> string {
        match &s_lock(&self.x_slot(conn)).m_Stream {
            Some(stream) => self.m_Connector.get_conn_description(stream),
            None => b"NULL".to_vec(),
        }
    }

    fn x_send_packet(&self, conn: TConn, packet: &CID2_Request_Packet) -> R<()> {
        self.x_with_connection(conn, |conn_info| s_write(conn_info.m_Stream.as_mut().unwrap(), packet))
    }

    fn x_receive_reply(&self, conn: TConn) -> R<CID2_Reply> {
        self.x_with_connection(conn, |conn_info| {
            let stream = conn_info.m_Stream.as_mut().unwrap();
            let reply = s_read(stream)?;
            if stream.bad() {
                NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("failed to receive reply: ", self.m_Connector.get_conn_description(stream)));
            }
            conn_info.mark_as_good();
            Ok(reply)
        })
    }
}
