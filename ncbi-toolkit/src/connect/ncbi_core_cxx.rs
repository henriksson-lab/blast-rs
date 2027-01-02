//! connect/ncbi_core_cxx: the messages of the connection library go to the diagnostics of the toolkit, and its registry is the
//! configuration of the application.
//!
//! Left out: the tracing of these calls, and the hooks for the "chaos monkey". `CConnIniter`, which installs the callbacks at the first
//! connection, only has to seed the random numbers here.
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_util::{ENcbiRequestID, eNcbiRequestID_HitID, eNcbiRequestID_SID};
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::*;
use crate::corelib::request_ctx::CRequestContext;
use crate::corelib::string;
use std::sync::Once;
use std::sync::atomic::Ordering::Relaxed;

/// `s_REG_Get()`
pub fn s_reg_get(section: &[u8], name: &[u8], value: &mut string, value_size: usize) -> i32 {
    let item = match CNcbiApplicationAPI::instance() {
        Some(app) => app.get_config().get(section, name),
        None => string::new(),
    };
    if item.is_empty() {
        return -1; /* success, unmodified */
    }
    let len = item.len().min(value_size - 1);
    *value = cut0(&item[..len]).to_vec();
    (len == item.len()) as i32
}

/// `s_LOG_Handler()`
#[track_caller]
pub fn s_log_handler(code: i32, subcode: i32, level: ELOG_Level, message: &[u8]) {
    let level = match level {
        eLOG_Trace => return,
        eLOG_Note => eDiag_Info,
        eLOG_Warning => eDiag_Warning,
        eLOG_Error => eDiag_Error,
        eLOG_Critical => eDiag_Critical,
        _ => eDiag_Fatal,
    };
    err_post_x(code, subcode, level, message.trim_ascii_end());
}

/// `s_GetAppName()`
pub fn s_get_app_name() -> Option<string> {
    CNcbiApplicationAPI::instance().map(|app| app.get_program_display_name())
}

/// `s_GetRequestID()`. The trace state and trace parent of the request context are always empty in a program.
pub fn s_get_request_id(reqid: ENcbiRequestID) -> string {
    match reqid {
        eNcbiRequestID_SID => CRequestContext::get_session_id(),
        eNcbiRequestID_HitID => CRequestContext::get_next_sub_hit_id(),
        _ => string::new(),
    }
}

/// `CConnIniter::CConnIniter()`
pub fn conn_initer() {
    static s_ConnectInit: Once = Once::new();
    s_ConnectInit.call_once(|| x_srand(x_time() ^ g_ncbi_connect_srand_addend()));
}

/// `g_NCBI_ConnectSrandAddend()`
pub fn g_ncbi_connect_srand_addend() -> u32 {
    std::process::id()
}

/// `time(0)`
pub(super) fn x_time() -> u32 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |t| t.as_secs() as u32)
}

/// `RAND_MAX`
pub(super) const X_RAND_MAX: u32 = 0x7FFFFFFF;
static s_Random: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(1);

/// Seeds the random numbers, `srand()`
pub(super) fn x_srand(seed: u32) {
    g_NCBI_ConnectRandomSeed.store(seed, Relaxed);
    s_Random.store(seed, Relaxed);
}

/// `rand()`, as in the library of macOS: the "minimal standard" generator of Park and Miller
pub(super) fn x_rand() -> usize {
    let x = match s_Random.load(Relaxed) {
        0 => 123459876,
        x => x,
    };
    let x = (x as u64 * 16807 % 0x7FFFFFFF) as u32;
    s_Random.store(x, Relaxed);
    x as usize
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    #[test]
    fn random_numbers() {
        for seed in [0, 1, 2, 12345, 0x7FFFFFFE, 0x7FFFFFFF, u32::MAX] {
            super::x_srand(seed);
            unsafe { libc::srand(seed) };
            for i in 0..1000 {
                assert_eq!(super::x_rand(), unsafe { libc::rand() } as usize, "{seed} {i}");
            }
        }
    }
}
