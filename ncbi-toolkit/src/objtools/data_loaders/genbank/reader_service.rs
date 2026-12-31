//! objtools/data_loaders/genbank/reader_service: connections of a reader to its service, which avoid the servers that failed before.
//!
//! Left out: messages for debugging (`GENBANK_CONN_DEBUG`).
use crate::STR;
use crate::connect::ncbi_conn_stream::*;
use crate::connect::ncbi_connection::*;
use crate::connect::ncbi_connutil::*;
use crate::connect::ncbi_core::*;
use crate::connect::ncbi_http_connector::fHTTP_NoAutoRetry;
use crate::connect::ncbi_server_info::*;
use crate::connect::ncbi_service::*;
use crate::connect::ncbi_service_connector::SSERVICE_Extra;
use crate::connect::ncbi_types::*;
use crate::corelib::ncbi_config::CConfig;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::util::incr_time::*;
use std::sync::{Arc, Mutex, MutexGuard};

/// 20 seconds
const DEFAULT_TIMEOUT: i32 = 20;

const s_OpenTimeoutParams: SAllParams = SAllParams {
    m_Initial: SParam { m_ParamName: "open_timeout", m_ParamName2: None, m_DefaultValue: 5.0 },
    m_Maximal: SParam { m_ParamName: "open_timeout_max", m_ParamName2: Some("open_max"), m_DefaultValue: 30.0 },
    m_Multiplier: SParam { m_ParamName: "open_timeout_multiplier", m_ParamName2: Some("open_multiplier"), m_DefaultValue: 1.5 },
    m_Increment: SParam { m_ParamName: "open_timeout_increment", m_ParamName2: Some("open_increment"), m_DefaultValue: 0.0 },
};

#[derive(Default)]
struct SServerScanInfo {
    m_TotalCount: i32,
    m_SkippedCount: i32,
    m_CurrentServer: Option<Arc<SSERV_Info>>,
    m_SkipServers: Vec<Arc<SSERV_Info>>,
}

impl SServerScanInfo {
    fn skip_server(&mut self, server: &SSERV_Info) -> bool {
        self.m_TotalCount += 1;
        if self.m_SkipServers.iter().any(|it| serv_equal_info(server, it)) {
            self.m_SkippedCount += 1;
            return true;
        }
        false
    }

    fn reset(&mut self) {
        self.m_TotalCount = 0;
        self.m_SkippedCount = 0;
        self.m_CurrentServer = None;
    }

    fn get_next_info(&mut self, iter: &mut SSERV_IterTag) -> Option<Arc<SSERV_Info>> {
        let mut info = serv_get_next_info(iter);
        while info.as_ref().is_some_and(|info| self.skip_server(info)) {
            info = serv_get_next_info(iter);
        }
        self.m_CurrentServer = info.clone();
        info
    }
}

fn x_lock<T>(data: &Mutex<T>) -> MutexGuard<'_, T> {
    data.lock().unwrap_or_else(|e| e.into_inner())
}

#[derive(Default)]
pub struct SConnInfo {
    pub m_Stream: Option<CConn_IOStream>,
    m_ServerInfo: Option<Arc<SSERV_Info>>,
}

impl SConnInfo {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn mark_as_good(&mut self) {
        self.m_ServerInfo = None;
    }
}

pub struct CReaderServiceConnector {
    m_ServiceName: string,
    m_Timeout: i32,
    m_OpenTimeout: CIncreasingTime,
    m_SkipServers: Mutex<Vec<Arc<SSERV_Info>>>,
}

impl CReaderServiceConnector {
    pub fn new(service_name: string) -> Self {
        CReaderServiceConnector {
            m_ServiceName: service_name,
            m_Timeout: DEFAULT_TIMEOUT,
            m_OpenTimeout: CIncreasingTime::new(&s_OpenTimeoutParams),
            m_SkipServers: Mutex::new(Vec::new()),
        }
    }

    pub fn get_service_name(&self) -> &string {
        &self.m_ServiceName
    }

    pub fn set_timeout_to(&self) -> STimeout {
        Self::x_set_timeout_to(self.m_Timeout as f64)
    }

    fn set_open_timeout_to(&self, error_count: i32) -> STimeout {
        Self::x_set_timeout_to(self.m_OpenTimeout.get_time(error_count))
    }

    pub fn init_timeouts(&mut self, conf: CConfig, driver_name: &str) -> Result<(), CException> {
        self.m_Timeout = conf.get_int(driver_name, "timeout", DEFAULT_TIMEOUT);
        self.m_OpenTimeout.init(conf, &s_OpenTimeoutParams)
    }

    pub fn connect(&self, error_count: i32) -> Result<SConnInfo, CException> {
        let mut info = SConnInfo::new();
        let tmout = self.set_open_timeout_to(error_count);
        let service_name = &self.m_ServiceName[..];
        if service_name.starts_with(b"http://") || service_name.starts_with(b"https://") {
            let mut stream = CConn_IOStream::new_http(Some(service_name), None, "", None, None, 0, kDefaultTimeout)?;
            if let Some(conn) = stream.get_conn() {
                conn_wait(conn, eIO_Write, tmout);
            }
            info.m_Stream = Some(stream);
            return Ok(info);
        }
        let mut net_info = conn_net_info_create(service_name);
        if let Some(net_info) = &mut net_info {
            net_info.max_try = 1;
        }
        let skip_servers = x_lock(&self.m_SkipServers).clone();
        let scan_info = Arc::new(Mutex::new(SServerScanInfo { m_SkipServers: skip_servers, ..Default::default() }));
        let (scan1, scan2) = (scan_info.clone(), scan_info.clone());
        let params = SSERVICE_Extra {
            reset: Some(Box::new(move || x_lock(&scan1).reset())),
            get_next_info: Some(Box::new(move |iter| x_lock(&scan2).get_next_info(iter))),
            flags: fHTTP_NoAutoRetry,
            ..Default::default()
        };
        let mut stream = CConn_IOStream::new_service(service_name, fSERV_Any, net_info.as_ref(), params, tmout)?;
        if let Some(conn) = stream.get_conn() {
            conn_wait(conn, eIO_Write, tmout);
            info.m_ServerInfo = x_lock(&scan_info).m_CurrentServer.clone();
        }
        info.m_Stream = Some(stream);
        let scan_info = x_lock(&scan_info);
        let mut skip_servers = x_lock(&self.m_SkipServers);
        if !skip_servers.is_empty() && scan_info.m_TotalCount == scan_info.m_SkippedCount {
            // all servers are skipped, reset the list
            skip_servers.clear();
        }
        Ok(info)
    }

    pub fn get_conn_description(&self, stream: &CConn_IOStream) -> string {
        match stream.description() {
            Some(descr) => STR!(self.m_ServiceName, " -> ", descr),
            None => self.m_ServiceName.clone(),
        }
    }

    pub fn remember_if_bad(&self, conn_info: &mut SConnInfo) {
        if let Some(info) = conn_info.m_ServerInfo.take() {
            // server failed without any correct reply
            x_lock(&self.m_SkipServers).push(info);
        }
    }

    fn x_set_timeout_to(timeout: f64) -> STimeout {
        let sec = timeout as u32;
        STimeout { sec, usec: ((timeout - sec as f64) * 1e6) as u32 }
    }
}
