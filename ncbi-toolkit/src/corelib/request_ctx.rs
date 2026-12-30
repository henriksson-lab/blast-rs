//! corelib/request_ctx: the identifiers of this run and of its requests, which are sent along with each request to a server.
//!
//! Only the session id and the hit id with its numbered parts are here, with `CDiagContext`'s functions for them. Left out: everything for
//! programs that serve requests, and the log messages about the ids, which only the "new" log format has.
use super::ncbi_param::{g_get_config_string, get_env};
use super::ncbithr::CThread;
use super::string;
use std::cell::RefCell;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};
use std::time::{SystemTime, UNIX_EPOCH};

const kUID_InitBase: u64 = 212;
const kUID_Mult: u64 = 1265;

/// `CDiagContext`
pub struct CDiagContext;

fn time() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs())
}

impl CDiagContext {
    /// Name of this computer
    pub fn get_host() -> string {
        let ncbi_host = get_env(b"NCBI_HOST");
        if !ncbi_host.is_empty() {
            return ncbi_host;
        }
        unsafe {
            let mut buf: libc::utsname = std::mem::zeroed();
            if libc::uname(&mut buf) >= 0 {
                return std::ffi::CStr::from_ptr(buf.nodename.as_ptr()).to_bytes().to_vec();
            }
        }
        get_env(b"SERVER_ADDR")
    }

    fn x_create_uid() -> u64 {
        let mut base = kUID_InitBase;
        for c in Self::get_host() {
            base = base.wrapping_mul(kUID_Mult).wrapping_add(c as i8 as i64 as u64);
        }
        base &= 0xFFFF;
        // The low 4 bits are reserved for GUID generator version number.
        (base << 48) | ((std::process::id() as u64 & 0xFFFF) << 32) | ((time() & 0xFFFFFFF) << 4) | 1
    }

    pub fn get_uid() -> u64 {
        static m_UID: AtomicU64 = AtomicU64::new(0);
        static s_CreateGUIDMutex: Mutex<()> = Mutex::new(());
        if m_UID.load(Relaxed) == 0 {
            let _guard = s_CreateGUIDMutex.lock();
            if m_UID.load(Relaxed) == 0 {
                m_UID.store(Self::x_create_uid(), Relaxed);
            }
        }
        m_UID.load(Relaxed)
    }

    /// The id with the current time
    pub fn update_uid() -> u64 {
        // Clear old timestamp, add current timestamp
        (Self::get_uid() & !(0xFFFFFFF << 4)) | ((time() & 0xFFFFFFF) << 4)
    }

    pub fn get_string_uid(uid: u64) -> string {
        format!("{uid:016X}").into_bytes()
    }

    fn x_get_next_hit_id() -> string {
        static s_HitIdCounter: AtomicU32 = AtomicU32::new(0);
        let hi = Self::get_uid();
        let tid = (CThread::get_self() as u64 & 0xFFFFFF) << 40;
        let us = (s_HitIdCounter.fetch_add(1, Relaxed) + 1) as u64 & 0xFFFF;
        // the id of the request is 0
        format!("{:016X}{:016X}", hi, tid | us).into_bytes()
    }

    pub fn get_default_client_ip() -> string {
        g_get_config_string("Log", "Client_Ip", "NCBI_LOG_CLIENT_IP", "")
    }

    /// The session id of the environment, or empty
    pub fn get_default_session_id() -> string {
        static m_DefaultSessionId: Mutex<string> = Mutex::new(string::new());
        let mut id = m_DefaultSessionId.lock().unwrap_or_else(|e| e.into_inner());
        if id.is_empty() {
            *id = CRequestContext::select_last_session_id(&g_get_config_string("Log", "Http_Session_Id", "HTTP_NCBI_SID", ""));
            if id.is_empty() {
                *id = CRequestContext::select_last_session_id(&g_get_config_string("Log", "Session_Id", "NCBI_LOG_SESSION_ID", ""));
            }
        }
        id.clone()
    }

    /// `x_GetDefaultHitID(eHitID_NoCreate)`: the hit id of the environment, or empty
    fn x_get_default_hit_id() -> &'static string {
        static m_DefaultHitId: OnceLock<string> = OnceLock::new();
        m_DefaultHitId.get_or_init(|| {
            let id = CRequestContext::select_last_hit_id(&g_get_config_string("Log", "Http_Hit_Id", "HTTP_NCBI_PHID", ""));
            if !id.is_empty() {
                return id;
            }
            let mut phid = CRequestContext::select_last_hit_id(&g_get_config_string("Log", "Hit_Id", "NCBI_LOG_HIT_ID", ""));
            if !phid.is_empty() {
                let env_job_id = get_env(b"JOB_ID");
                let mut env_task_id = get_env(b"SGE_TASK_ID");
                if env_task_id.iter().any(|c| !c.is_ascii_digit()) {
                    // If task id is 'undefined', set it to 1 - it's a job with just one task.
                    env_task_id = b"1".to_vec();
                }
                if !env_job_id.is_empty() && !env_task_id.is_empty() {
                    let jid = [b".000", &env_job_id[..]].concat();
                    let tid = [b".00", &env_task_id[..]].concat();
                    let find = |s: &[u8], what: &[u8]| s.windows(what.len()).position(|w| w == what);
                    match find(&phid, &jid) {
                        None => {
                            // No current job id in the phid.
                            phid.extend(jid);
                            phid.extend(tid);
                        }
                        // Job id is already in the phid. Check task id.
                        Some(jid_pos) => {
                            if find(&phid[jid_pos + jid.len()..], &tid).is_none() {
                                // New task in the same job.
                                phid.extend(tid);
                            }
                            // else - task id already in the phid. Ignore.
                        }
                    }
                }
            }
            phid
        })
    }
}

#[derive(Default)]
struct SRequestContextData {
    m_SessionID: string,
    m_HitID: string,
    m_SubHitID: u32,
}

thread_local! {
    /// each thread has its context
    static s_Context: RefCell<SRequestContextData> = RefCell::default();
}

/// `CRequestContext`: that of the current thread
pub struct CRequestContext;

impl CRequestContext {
    pub fn select_last_hit_id(hit_ids: &[u8]) -> string {
        // Empty string or single value - return as-is.
        if !hit_ids.iter().any(|c| b", ".contains(c)) {
            return hit_ids.to_vec();
        }
        // '+' is a temporary workaround for mismatched encoding/decoding of spaces.
        hit_ids.split(|c| b", +".contains(c)).rfind(|s| !s.is_empty()).unwrap_or(b"").to_vec()
    }

    pub fn select_last_session_id(session_ids: &[u8]) -> string {
        // Empty string or single value - return as-is.
        if !session_ids.iter().any(|c| b", ".contains(c)) {
            return session_ids.to_vec();
        }
        session_ids.split(|c| b", ".contains(c)).rfind(|s| !s.is_empty() && *s != b"UNK_SESSION").unwrap_or(b"").to_vec()
    }

    /// `IsSetSessionID`: if there is one already, or one in the environment
    pub fn is_set_session_id() -> bool {
        s_Context.with_borrow(|ctx| !ctx.m_SessionID.is_empty()) || !CDiagContext::get_default_session_id().is_empty()
    }

    pub fn get_session_id() -> string {
        s_Context.with_borrow_mut(|ctx| {
            if ctx.m_SessionID.is_empty() {
                let def_sid = CDiagContext::get_default_session_id();
                if !def_sid.is_empty() {
                    return def_sid;
                }
                // SetSessionID(); the id of the request is 0
                ctx.m_SessionID = [&CDiagContext::get_string_uid(CDiagContext::update_uid())[..], b"_0000SID"].concat();
            }
            ctx.m_SessionID.clone()
        })
    }

    /// `GetHitID`: the one of the environment, or one made now
    pub fn get_hit_id() -> string {
        let phid = CDiagContext::x_get_default_hit_id();
        if !phid.is_empty() {
            return phid.clone();
        }
        s_Context.with_borrow_mut(|ctx| {
            if ctx.m_HitID.is_empty() {
                ctx.m_HitID = CDiagContext::x_get_next_hit_id();
            }
            ctx.m_HitID.clone()
        })
    }

    /// The hit id with the next number
    pub fn get_next_sub_hit_id() -> string {
        // Default hit id always uses shared sub-hit counter.
        static s_SharedSubHitId: AtomicU32 = AtomicU32::new(0);
        let phid = CDiagContext::x_get_default_hit_id();
        if !phid.is_empty() {
            return [phid, format!(".{}", s_SharedSubHitId.fetch_add(1, Relaxed) + 1).as_bytes()].concat();
        }
        s_Context.with_borrow_mut(|ctx| {
            if ctx.m_HitID.is_empty() {
                // If there's no hit id available, create a new one.
                ctx.m_HitID = CDiagContext::x_get_next_hit_id();
            }
            ctx.m_SubHitID += 1;
            [&ctx.m_HitID[..], format!(".{}", ctx.m_SubHitID).as_bytes()].concat()
        })
    }
}
