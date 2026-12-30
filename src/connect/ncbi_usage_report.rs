//! connect/ncbi_usage_report: `CUsageReport`, telling NCBI how a program is used
//!
//! Reports are sent by a thread of their own as GET requests to `NCBI_USAGE_REPORT_URL`. Left out: `CUsageReportJob` with its states, for
//! programs that want to know what became of a report, and `CheckConnection()`. The defaults for a program are set by
//! `CUsageReportAPI`, as in the original; nothing is sent unless it is enabled there, and never if the environment has `DO_NOT_TRACK`.
use super::ncbi_http_session::CHttpSession;
use super::ncbi_types::STimeout;
use crate::STR;
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbi_url::{CUrl, eUrlEnc_URIQueryValue, url_encode};
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::{CDiagCollectGuard, ECollectAction, eDiag_Critical, eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::terminate_on_error;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use std::collections::{BTreeMap, VecDeque};
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

const kDefault_URL: &str = "https://www.ncbi.nlm.nih.gov/stat";
const kDefault_MaxQueueSize: usize = 100;

/// What `SetTimeout()` and `SetRetries()` set: seconds and a number, or the defaults of the connection
static gs_Conn: Mutex<(Option<f64>, Option<u16>)> = Mutex::new((None, None));
static gs_IsEnabled: AtomicBool = AtomicBool::new(false);

/// Global settings related to reporting in the application
pub struct CUsageReportAPI;

impl CUsageReportAPI {
    /// Whether it is turned on, and the environment has no objection
    pub fn is_enabled() -> bool {
        if !gs_IsEnabled.load(Relaxed) {
            return false;
        }
        let Some(do_not_track) = std::env::var_os("DO_NOT_TRACK") else { return true };
        use std::os::unix::ffi::OsStrExt;
        // any other value than false is a yes
        matches!(NStr::string_to_bool(do_not_track.as_bytes()), Ok(false))
    }

    pub fn set_enabled(enable: bool) {
        gs_IsEnabled.store(enable, Relaxed);
    }

    pub fn get_url() -> string {
        g_get_config_string("USAGE_REPORT", "URL", "NCBI_USAGE_REPORT_URL", kDefault_URL)
    }

    fn get_app_name() -> string {
        let name = CNcbiApplicationAPI::instance().map(|app| app.get_program_display_name()).unwrap_or_default();
        if name.is_empty() { g_get_config_string("USAGE_REPORT", "AppName", "NCBI_USAGE_REPORT_APPNAME", "") } else { name }
    }

    fn get_max_queue_size() -> usize {
        let value = g_get_config_string("USAGE_REPORT", "MaxQueueSize", "NCBI_USAGE_REPORT_MAXQUEUESIZE", "");
        NStr::string_to_int(&value, 0, 10).map_or(kDefault_MaxQueueSize, |x| x as usize)
    }

    pub fn set_timeout(seconds: f64) {
        gs_Conn.lock().unwrap_or_else(|e| e.into_inner()).0 = Some(seconds);
    }

    pub fn set_retries(retries: u16) {
        gs_Conn.lock().unwrap_or_else(|e| e.into_inner()).1 = Some(retries);
    }
}

/// The parameters of a report, encoded
#[derive(Default, Clone)]
pub struct CUsageReportParameters {
    m_Params: BTreeMap<string, string>,
}

impl CUsageReportParameters {
    pub fn add(&mut self, name: &[u8], value: &[u8]) -> &mut Self {
        self.m_Params.insert(url_encode(name, eUrlEnc_URIQueryValue), url_encode(value, eUrlEnc_URIQueryValue));
        self
    }

    pub fn to_string(&self) -> string {
        let params: Vec<string> = self.m_Params.iter().map(|(name, value)| STR!(name, "=", value)).collect();
        params.join(&b'&')
    }
}

/// `s_GetOS`
fn s_get_os() -> &'static str {
    match std::env::consts::FAMILY {
        "windows" => "MSWIN",
        _ => "UNIX",
    }
}

#[derive(Clone, Copy, PartialEq)]
pub enum EWait {
    eAlways,
    /// Do not try to send remaining jobs in the queue if all previous attempts failed
    eSkipIfNoConnection,
}
pub use EWait::*;

#[derive(Default)]
struct SState {
    m_Queue: VecDeque<string>,
    m_IsFinishing: bool,
    /// `m_IsWaiting`, `m_WaitMode`, `m_WaitDeadline`
    m_Waiting: Option<(bool, Option<Instant>)>,
    m_CountTotal: usize,
    m_CountSent: usize,
}

#[derive(Default)]
struct SShared {
    m_State: Mutex<SState>,
    m_ThreadSignal: Condvar,
}

impl SShared {
    fn lock(&self) -> MutexGuard<'_, SState> {
        self.m_State.lock().unwrap_or_else(|e| e.into_inner())
    }
}

/// Sends reports
pub struct CUsageReport {
    m_IsEnabled: bool,
    m_DefaultParams: string,
    m_URL: string,
    m_MaxQueueSize: usize,
    m_Thread: Option<JoinHandle<()>>,
    m_Shared: Arc<SShared>,
}

impl CUsageReport {
    /// With the version of the package, which is what the application has as its own until it sets another one. It has no name then.
    pub fn new(app_version: &[u8]) -> Self {
        let mut params = CUsageReportParameters::default();
        for (name, value) in [("appname", CUsageReportAPI::get_app_name()), ("version", app_version.to_vec()), ("os", s_get_os().into())] {
            if !value.is_empty() {
                params.add(name.as_bytes(), &value);
            }
        }
        CUsageReport {
            m_IsEnabled: true,
            m_DefaultParams: params.to_string(),
            m_URL: CUsageReportAPI::get_url(),
            m_MaxQueueSize: CUsageReportAPI::get_max_queue_size(),
            m_Thread: None,
            m_Shared: Arc::default(),
        }
    }

    pub fn set_enabled(&mut self, enable: bool) {
        self.m_IsEnabled = enable;
    }

    pub fn is_enabled(&self) -> bool {
        self.m_IsEnabled && CUsageReportAPI::is_enabled() && !self.m_Shared.lock().m_IsFinishing
    }

    /// `Send`, `x_SendAsync`
    pub fn send(&mut self, params: &CUsageReportParameters) {
        if !self.is_enabled() {
            return;
        }
        let mut state = self.m_Shared.lock();
        if state.m_Queue.len() >= self.m_MaxQueueSize {
            return; // eRejected
        }
        state.m_Queue.push_back(params.to_string());
        drop(state);
        if self.m_Thread.is_none() {
            let (shared, url) = (self.m_Shared.clone(), STR!(self.m_URL, "?", self.m_DefaultParams));
            match std::thread::Builder::new().spawn(move || Self::x_thread_handler(&shared, &url)) {
                Ok(thread) => self.m_Thread = Some(thread),
                Err(_) => {
                    self.set_enabled(false);
                    err_post(eDiag_Warning, b"CUsageReport:: Unable to start reporting thread, reporting has disabled");
                    return;
                }
            }
        }
        self.m_Shared.m_ThreadSignal.notify_all();
    }

    /// `x_Send`
    fn x_send(url: &string, extra_params: &string) -> bool {
        // Silent all messages
        let _diag_guard = CDiagCollectGuard::new(eDiag_Critical, ECollectAction::eDiscard);
        let url = if extra_params.is_empty() { url.clone() } else { STR!(url, "&", extra_params) };
        let (timeout, retries) = *gs_Conn.lock().unwrap_or_else(|e| e.into_inner());
        let timeout = timeout.map(|x| STimeout { sec: x as u32, usec: (x.fract() * 1e6) as u32 });
        let response = terminate_on_error(CUrl::new(&url).and_then(|url| CHttpSession.get(&url, timeout, retries)));
        response.get_status_code() == 200
    }

    /// Wait until all previously initiated asynchronous reports have been taken by the thread, or until the timeout
    pub fn wait(&mut self, how: EWait) {
        if self.m_Thread.is_none() {
            return;
        }
        let v = g_get_config_string("USAGE_REPORT", "WaitTimeout", "NCBI_USAGE_REPORT_WAIT_TIMEOUT", "-1");
        let v = String::from_utf8_lossy(&v).trim().parse::<f64>().unwrap_or(-1.0);
        let deadline = Duration::try_from_secs_f64(v).ok().and_then(|x| Instant::now().checked_add(x));
        let mut state = self.m_Shared.lock();
        if state.m_IsFinishing {
            return;
        }
        state.m_Waiting = Some((how == eSkipIfNoConnection, deadline));
        self.m_Shared.m_ThreadSignal.notify_all();
        while state.m_Waiting.is_some() && !state.m_Queue.is_empty() {
            state = self.m_Shared.m_ThreadSignal.wait(state).unwrap_or_else(|e| e.into_inner());
        }
        state.m_Waiting = None;
    }

    /// Finish reporting: what is in the queue is not sent, but what is on its way is
    pub fn finish(&mut self) {
        let mut state = self.m_Shared.lock();
        state.m_Queue.clear();
        state.m_IsFinishing = true;
        self.m_Shared.m_ThreadSignal.notify_all();
        drop(state);
        if let Some(thread) = self.m_Thread.take() {
            let _ = thread.join();
        }
    }

    fn x_thread_handler(shared: &SShared, url: &string) {
        let mut state = shared.lock();
        loop {
            if state.m_IsFinishing {
                return;
            }
            if let Some((skip, deadline)) = state.m_Waiting
                && (skip && state.m_CountTotal > 0 && state.m_CountSent == 0 || deadline.is_some_and(|x| Instant::now() >= x))
            {
                state.m_Waiting = None;
                shared.m_ThreadSignal.notify_all();
            } else if !CUsageReportAPI::is_enabled() {
                state.m_Queue.clear();
                shared.m_ThreadSignal.notify_all();
            } else if let Some(job) = state.m_Queue.pop_front() {
                shared.m_ThreadSignal.notify_all();
                drop(state);
                let res = Self::x_send(url, &job);
                state = shared.lock();
                state.m_CountTotal += 1;
                state.m_CountSent += res as usize;
                continue;
            }
            state = shared.m_ThreadSignal.wait(state).unwrap_or_else(|e| e.into_inner());
        }
    }
}

impl Drop for CUsageReport {
    fn drop(&mut self) {
        self.finish();
    }
}
