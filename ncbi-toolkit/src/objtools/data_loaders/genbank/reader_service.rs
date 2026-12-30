//! objtools/data_loaders/genbank/reader_service: connections of a reader to its service, which avoid the servers that failed before.
//!
//! Left out: messages for debugging (`GENBANK_CONN_DEBUG`).
use crate::STR;
use crate::connect::ncbi_conn_stream::*;
use crate::connect::ncbi_connection::*;
use crate::connect::ncbi_connutil::*;
use crate::connect::ncbi_core::*;
use crate::connect::ncbi_http_connector::fHTTP_NoAutoRetry;
use crate::connect::ncbi_priv::cs;
use crate::connect::ncbi_server_info::*;
use crate::connect::ncbi_service::*;
use crate::connect::ncbi_service_connector::SSERVICE_Extra;
use crate::connect::ncbi_types::*;
use crate::corelib::ncbi_config::CConfig;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::util::incr_time::*;
use core::ffi::c_void;
use core::ptr::null;
use std::ffi::CString;
use std::sync::Mutex;

/// 20 seconds
const DEFAULT_TIMEOUT: i32 = 20;

const s_OpenTimeoutParams: SAllParams = SAllParams {
    m_Initial: SParam { m_ParamName: "open_timeout", m_ParamName2: None, m_DefaultValue: 5.0 },
    m_Maximal: SParam { m_ParamName: "open_timeout_max", m_ParamName2: Some("open_max"), m_DefaultValue: 30.0 },
    m_Multiplier: SParam { m_ParamName: "open_timeout_multiplier", m_ParamName2: Some("open_multiplier"), m_DefaultValue: 1.5 },
    m_Increment: SParam { m_ParamName: "open_timeout_increment", m_ParamName2: Some("open_increment"), m_DefaultValue: 0.0 },
};

/// An `SSERV_Info` of its own, freed at the end
struct CServInfo(*mut SSERV_Info);
// Safety: nothing else has the pointer
unsafe impl Send for CServInfo {}

impl CServInfo {
    unsafe fn new(info: *const SSERV_Info) -> Self {
        CServInfo(serv_copy_info(info))
    }
}

impl Drop for CServInfo {
    fn drop(&mut self) {
        unsafe { libc::free(self.0.cast()) }
    }
}

struct SServerScanInfo {
    m_TotalCount: i32,
    m_SkippedCount: i32,
    m_CurrentServer: *const SSERV_Info,
    /// a copy, as the stream may live longer than the original
    m_SkipServers: Vec<CServInfo>,
}

impl SServerScanInfo {
    unsafe fn skip_server(&mut self, server: *const SSERV_Info) -> bool {
        self.m_TotalCount += 1;
        if self.m_SkipServers.iter().any(|it| serv_equal_info(server, it.0)) {
            self.m_SkippedCount += 1;
            return true;
        }
        false
    }
}

unsafe fn s_scan_info_reset(data: *mut c_void) {
    let scan_info = &mut *data.cast::<SServerScanInfo>();
    scan_info.m_TotalCount = 0;
    scan_info.m_SkippedCount = 0;
    scan_info.m_CurrentServer = null();
}

unsafe fn s_scan_info_get_next_info(data: *mut c_void, iter: SERV_ITER) -> *const SSERV_Info {
    let scan_info = &mut *data.cast::<SServerScanInfo>();
    let mut info = serv_get_next_info(iter);
    while !info.is_null() && scan_info.skip_server(info) {
        info = serv_get_next_info(iter);
    }
    scan_info.m_CurrentServer = info;
    info
}

pub struct SConnInfo {
    /// first, as closing it uses the scan's data
    pub m_Stream: Option<CConn_IOStream>,
    m_ServerInfo: Option<CServInfo>,
    _m_ScanInfo: Option<Box<SServerScanInfo>>,
}

// Safety: the pointers in the scan's data are only used by the stream
unsafe impl Send for SConnInfo {}

impl SConnInfo {
    pub fn new() -> Self {
        SConnInfo { m_Stream: None, m_ServerInfo: None, _m_ScanInfo: None }
    }

    pub fn mark_as_good(&mut self) {
        self.m_ServerInfo = None;
    }
}

pub struct CReaderServiceConnector {
    m_ServiceName: string,
    m_Timeout: i32,
    m_OpenTimeout: CIncreasingTime,
    m_SkipServers: Mutex<Vec<CServInfo>>,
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
        let service_name = CString::new(self.m_ServiceName.clone()).unwrap_or_default();
        unsafe {
            if self.m_ServiceName.starts_with(b"http://") || self.m_ServiceName.starts_with(b"https://") {
                info.m_Stream = Some(CConn_IOStream::new_http(Some(&service_name), null(), c"", None, None, core::ptr::null_mut(), 0, kDefaultTimeout)?);
            } else {
                let net_info = CConnNetInfo(conn_net_info_create(service_name.as_ptr()));
                if !net_info.0.is_null() {
                    (*net_info.0).max_try = 1;
                }
                let skip_servers = self.m_SkipServers.lock().unwrap_or_else(|e| e.into_inner()).iter().map(|it| CServInfo::new(it.0)).collect();
                let mut scan_ptr = Box::new(SServerScanInfo { m_TotalCount: 0, m_SkippedCount: 0, m_CurrentServer: null(), m_SkipServers: skip_servers });
                let params = SSERVICE_Extra {
                    data: (&raw mut *scan_ptr).cast(),
                    reset: Some(s_scan_info_reset),
                    get_next_info: Some(s_scan_info_get_next_info),
                    flags: fHTTP_NoAutoRetry,
                    ..Default::default()
                };
                info.m_Stream = Some(CConn_IOStream::new_service(&service_name, fSERV_Any, net_info.0, &params, &tmout)?);
                info._m_ScanInfo = Some(scan_ptr);
            }
            let stream = info.m_Stream.as_ref().unwrap();
            if !stream.bad() {
                conn_wait(stream.get_conn(), eIO_Write, &tmout);
                if let Some(scan_info) = &info._m_ScanInfo
                    && !(&raw const scan_info.m_CurrentServer).read_volatile().is_null()
                {
                    info.m_ServerInfo = Some(CServInfo::new(scan_info.m_CurrentServer));
                }
            }
            if let Some(scan_info) = &info._m_ScanInfo {
                let mut skip_servers = self.m_SkipServers.lock().unwrap_or_else(|e| e.into_inner());
                if !skip_servers.is_empty() && scan_info.m_TotalCount == scan_info.m_SkippedCount {
                    // all servers are skipped, reset the list
                    skip_servers.clear();
                }
            }
        }
        Ok(info)
    }

    pub fn get_conn_description(&self, stream: &CConn_IOStream) -> string {
        let mut ret = self.m_ServiceName.clone();
        let conn = stream.get_conn();
        if !conn.is_null() {
            unsafe {
                let descr = conn_description(conn);
                if !descr.is_null() {
                    ret = STR!(ret, " -> ", cs(descr));
                    libc::free(descr.cast());
                }
            }
        }
        ret
    }

    pub fn remember_if_bad(&self, conn_info: &mut SConnInfo) {
        if let Some(info) = conn_info.m_ServerInfo.take() {
            // server failed without any correct reply
            self.m_SkipServers.lock().unwrap_or_else(|e| e.into_inner()).push(info);
        }
    }

    fn x_set_timeout_to(timeout: f64) -> STimeout {
        let sec = timeout as u32;
        STimeout { sec, usec: ((timeout - sec as f64) * 1e6) as u32 }
    }
}
